//! The infrared structure, the finite remainder, the output modes and the schemes of the
//! two-loop QCD pieces at points where the master integrals are known without a transport:
//! exact nodes of the boundary grid (the shipped bank subset `data/cache/qcd`, and the
//! oracle's nodes N1-N4 as DiffExp vectors in `tests/qcd_data`) and the validation point of
//! `pphj_validation_results.txt` (the old worker's transported masters, shipped); and the
//! pole cancellation at points whose masters the default transport (the kernel) brings
//! from the shipped records.
//!
//! * Pole cancellation: the `eps^-2`, `eps^-1` coefficients of `ytqcd`, `ybqcd` equal
//!   Catani's operator on the one-loop amplitude, those of the closed-loop pieces vanish,
//!   for every subprocess, several scales, `nf` and schemes, at nodes and at transported
//!   points.
//! * The old worker's form factors at N1-N4 and at the validation point, every output mode,
//!   the printed validation numbers (one and two loops).
//! * The renormalisation-group structure of the scale dependence, the on-shell
//!   counterterms against the mass derivative of the one-loop amplitude, and the separate
//!   scale of the masses.
//!
//! The tests need `SYMBOLICA_LICENSE` for their threads; without it they run with one test
//! thread.

mod qcd_support;

use std::path::PathBuf;
use std::sync::Arc;

use pp_hj::calculator::{Calculator, NamedTerm, Points};
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::SmInputs;
use pp_hj::qcd::ir::{self, CataniOperator};
use pp_hj::masters::engine::EngineOptions;
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::nodes::NodeProvider;
use pp_hj::qcd::one_loop::{self, OneLoopInputs};
use pp_hj::qcd::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{QcdEvaluator, QcdOptions, QcdOutput, RenormalisationScale, Scheme, Subprocess};
use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude};
use pp_hj::qcd_amplitude::data::DiffExpVectorRecord;
use pp_hj::qcd_amplitude::labels::MassLabel;
use pp_hj::qcd_amplitude::masters::{DiffExpVector, MasterRules};
use pp_hj::symbolica::domains::float::{Complex, Float};
use pp_hj::{Contribution, Error};
use qcd_support::read;
use serde_json::Value;

type C = Complex<f64>;

const MH2: f64 = 15625.0;
const MT2: f64 = 359375.0 / 12.0;
const MB: f64 = 4.2;
const PI2: f64 = std::f64::consts::PI * std::f64::consts::PI;

const TWO_LOOP: [Contribution; 6] = [
    Contribution::TopTwoLoopQcd,
    Contribution::TopTwoLoopTopBubble,
    Contribution::TopTwoLoopBottomBubble,
    Contribution::BottomTwoLoopQcd,
    Contribution::BottomTwoLoopBottomBubble,
    Contribution::BottomTwoLoopTopBubble,
];

fn subset_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd")
}

/// Compile everything on this thread first (Symbolica), so the threads only evaluate.
fn warm_up() {
    MasterRules::shared().unwrap();
    for set in AmplitudeSet::ALL {
        for loops in [1, 2] {
            CompiledAmplitude::shared(set, loops).unwrap();
        }
    }
}

/// A grid node of the shipped subset: `sqrt(s)` in GeV and the angle index `m`,
/// `z = -t/(s - mH^2) = (7 + 66 m)/1400`.
fn node(sqrt_s: f64, m: u32) -> (f64, f64, f64) {
    let s = sqrt_s * sqrt_s;
    let t = -(s - MH2) * f64::from(7 + 66 * m) / 1400.0;
    (s, t, MH2 - s - t)
}

fn batch(s: f64, t: f64) -> KinematicsBatch<f64> {
    KinematicsBatch::from_s_t(vec![s], vec![t], MH2).unwrap()
}

/// The inputs at the grid's masses (the Yukawa couplings do not enter the providers).
fn grid_inputs(nf: u8, mass_scheme: Scheme, yukawa_scheme: Scheme) -> TwoLoopInputs {
    TwoLoopInputs {
        mh2: MH2,
        mt: MT2.sqrt(),
        mb: MB,
        yt: 1.0,
        yb: 1.0,
        nf,
        mass_scheme,
        yukawa_scheme,
        top_on_grid: true,
        bottom_on_grid: true,
    }
}

fn laurent(
    provider: &dyn QcdFormFactorProvider,
    contribution: Contribution,
    subprocess: Subprocess,
    points: &KinematicsBatch<f64>,
    inputs: &TwoLoopInputs,
) -> LaurentFormFactors {
    let list = if contribution.is_qcd_two_loop() {
        provider.two_loop(contribution, subprocess, points, inputs)
    } else {
        provider.one_loop(contribution, subprocess, points, inputs)
    };
    list.unwrap().remove(0).unwrap_or_else(|e| panic!("{contribution:?} {subprocess:?}: {e}"))
}

/// The amplitudes `eps^low..=eps^high` of a Laurent series at `L`.
fn orders(f: &LaurentFormFactors, low: i8, high: i8, log: f64) -> Vec<ir::Amplitude> {
    (low..=high).map(|o| f.at(o, log).unwrap()).collect()
}

fn norm(z: C) -> f64 {
    z.re.hypot(z.im)
}

fn difference(a: &[C; 4], b: &[C; 4]) -> [f64; 4] {
    std::array::from_fn(|i| norm(a[i] - b[i]))
}

// -------------------------------------------------------------------------------------
// Pole cancellation at the nodes of the shipped subset
// -------------------------------------------------------------------------------------

#[test]
fn poles_cancel_at_grid_nodes() {
    warm_up();
    let provider = Arc::new(NodeProvider::from_bank_dir(&subset_dir()).unwrap());
    // around the validation point, the corner of the grid (both angles), a high-energy line
    // and the end of the grid
    let nodes = [(996.0, 5), (1005.0, 8), (129.0, 20), (132.0, 21), (3012.0, 11), (30069.0, 1)];
    let scales = [62.5, 125.0, 500.0];
    let lines = std::thread::scope(|scope| {
        let handles: Vec<_> = nodes
            .iter()
            .map(|&(sqrt_s, m)| {
                let provider = provider.clone();
                scope.spawn(move || {
                    let (s, t, u) = node(sqrt_s, m);
                    let points = batch(s, t);
                    let mut worst = [0.0f64; 2];
                    let mut failures = Vec::new();
                    for subprocess in Subprocess::ALL {
                        let flavours: &[u8] = match subprocess {
                            Subprocess::GgHg | Subprocess::QgHq => &[3, 4, 5],
                            _ => &[4, 5],
                        };
                        for &nf in flavours {
                            // the schemes change only eps^0: once per subprocess
                            let schemes: &[(Scheme, Scheme)] = if nf == 5 {
                                &[(Scheme::MsBar, Scheme::MsBar), (Scheme::OnShell, Scheme::OnShell)]
                            } else {
                                &[(Scheme::MsBar, Scheme::MsBar)]
                            };
                            for &(mass, yukawa) in schemes {
                                let inputs = grid_inputs(nf, mass, yukawa);
                                for contribution in TWO_LOOP {
                                    let two = laurent(provider.as_ref(), contribution, subprocess, &points, &inputs);
                                    let partner = ir::infrared_partner(contribution)
                                        .map(|p| laurent(provider.as_ref(), p, subprocess, &points, &inputs));
                                    for mu in scales {
                                        let log = (mu * mu / MH2).ln();
                                        let op = CataniOperator::new(subprocess, s, t, u, mu, nf).unwrap();
                                        let one = partner.as_ref().map(|p| orders(p, 0, 1, log));
                                        let check = ir::check_poles(&orders(&two, -2, 0, log), one.as_deref(), &op);
                                        for k in 0..2 {
                                            worst[k] = worst[k].max(check.relative[k]);
                                        }
                                        if check.relative.iter().any(|&r| !(r <= 1e-12)) {
                                            failures.push(format!(
                                                "{sqrt_s}_{m} {subprocess:?} {contribution:?} nf {nf} {mass:?}/{yukawa:?} mu {mu}: {:?}",
                                                check.relative
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                    (format!("node {sqrt_s}_{m}: worst eps^-2 {:.1e}, eps^-1 {:.1e}", worst[0], worst[1]), failures)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect::<Vec<_>>()
    });
    let mut failures = Vec::new();
    for (line, f) in lines {
        eprintln!("{line}");
        failures.extend(f);
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// The pole check at points `(s, t)` (GeV^2) whose masters a provider transports (or reads):
/// every subprocess and two-loop piece, `nf = 4, 5`, `mu = 62.5, 125, 500` GeV; one thread
/// per point with a Symbolica licence, else one point after the other on the calling thread
/// (the transports need Symbolica's symbolic kernel, which without a licence serves one
/// thread). Returns the worst relative pole residues and the failures beyond `limit`.
fn poles_at(provider: Arc<GridProvider>, points: &[(&'static str, f64, f64)], limit: f64) -> (Vec<String>, Vec<String>) {
    let check = |name: &'static str, s: f64, t: f64| -> (String, Vec<String>) {
        let u = MH2 - s - t;
        let points = batch(s, t);
        let mut worst = [0.0f64; 2];
        let mut failures = Vec::new();
        for subprocess in Subprocess::ALL {
            for nf in [4u8, 5] {
                let inputs = grid_inputs(nf, Scheme::MsBar, Scheme::MsBar);
                for contribution in TWO_LOOP {
                    let two = laurent(provider.as_ref(), contribution, subprocess, &points, &inputs);
                    let partner = ir::infrared_partner(contribution)
                        .map(|p| laurent(provider.as_ref(), p, subprocess, &points, &inputs));
                    for mu in [62.5, 125.0, 500.0] {
                        let log = (mu * mu / MH2).ln();
                        let op = CataniOperator::new(subprocess, s, t, u, mu, nf).unwrap();
                        let one = partner.as_ref().map(|p| orders(p, 0, 1, log));
                        let poles = ir::check_poles(&orders(&two, -2, 0, log), one.as_deref(), &op);
                        for (w, &r) in worst.iter_mut().zip(&poles.relative) {
                            *w = w.max(r);
                        }
                        if poles.relative.iter().any(|&r| r.is_nan() || r > limit) {
                            failures.push(format!("{name} {subprocess:?} {contribution:?} nf {nf} mu {mu}: {:?}", poles.relative));
                        }
                    }
                }
            }
        }
        (
            format!(
                "{name} (sqrt(s) = {:.2} GeV, z = {:.4}): worst eps^-2 {:.1e}, eps^-1 {:.1e}",
                s.sqrt(),
                -t / (s - MH2),
                worst[0],
                worst[1]
            ),
            failures,
        )
    };
    let lines: Vec<(String, Vec<String>)> = if pp_hj::symbolic_guard::is_licensed() {
        std::thread::scope(|scope| {
            let handles: Vec<_> = points
                .iter()
                .map(|&(name, s, t)| {
                    let check = &check;
                    scope.spawn(move || check(name, s, t))
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        })
    } else {
        points.iter().map(|&(name, s, t)| check(name, s, t)).collect()
    };
    let mut out = Vec::new();
    let mut failures = Vec::new();
    for (line, f) in lines {
        out.push(line);
        failures.extend(f);
    }
    (out, failures)
}

/// `(s, t)` in GeV^2 of `sqrt(s)` in GeV and `z = -t/(s - mH^2)`.
fn at(sqrt_s: f64, z: f64) -> (f64, f64) {
    let s = sqrt_s * sqrt_s;
    (s, -z * (s - MH2))
}

#[test]
fn poles_cancel_at_transported_points() {
    warm_up();
    // the default provider (the kernel) on the shipped subset; points next to its records,
    // none of them a node: every two-loop vector is transported
    let provider = Arc::new(GridProvider::new(GridProviderOptions {
        engine: EngineOptions {
            directories: vec![subset_dir()],
            ..EngineOptions::default()
        },
        threads: Some(1),
        ..GridProviderOptions::default()
    }));
    let points: Vec<(&'static str, f64, f64)> = [("validation", 1000.7, 0.2899), ("high", 3010.3, 0.4801), ("end", 30080.5, 0.0091), ("threshold", 346.9, 0.33)]
        .into_iter()
        .map(|(name, root, z)| {
            let (s, t) = at(root, z);
            (name, s, t)
        })
        .collect();
    let (lines, failures) = poles_at(provider.clone(), &points, 1e-10);
    for line in &lines {
        eprintln!("{line}");
    }
    assert!(failures.is_empty(), "{failures:#?}");
    // every two-loop vector came from a transport
    let reports = provider.reports();
    assert!(reports.iter().filter(|r| r.piece.contains("qcd")).all(|r| r.vectors.iter().all(|v| v.system == "qcd-1l" || v.origin.is_transported())));
}

/// The campaign's near- and off-node points with the full grid: `PP_HJ_QCD_BANK_DIR`, the
/// directory of the full banks.
#[test]
#[ignore = "needs the full QCD banks (PP_HJ_QCD_BANK_DIR); about a minute"]
fn poles_cancel_at_transported_points_of_the_full_grid() {
    let Some(dir) = std::env::var_os("PP_HJ_QCD_BANK_DIR") else {
        panic!("PP_HJ_QCD_BANK_DIR is not set");
    };
    warm_up();
    let provider = Arc::new(GridProvider::new(GridProviderOptions {
        engine: EngineOptions {
            directories: vec![PathBuf::from(dir)],
            ..EngineOptions::default()
        },
        threads: Some(1),
        ..GridProviderOptions::default()
    }));
    let exact = |s: &str, t: &str| (qcd_support::rational(s).to_f64(), qcd_support::rational(t).to_f64());
    let points: Vec<(&'static str, f64, f64)> = [
        ("C1", "2253001/100", "-185350197/62500"),
        ("C2", "9006001/100", "-12959135241/1750000"),
        ("C3", "12327121/100", "-17901564723/250000"),
        ("C4", "20259001/100", "-243054513/250000"),
        ("C5", "64176121/100", "-70511882049/125000"),
        ("C6", "144024001/100", "-102592632363/250000"),
        ("C7", "576048001/100", "-5739684640491/1750000"),
        ("C8", "8116388281/100", "-20181571717347/250000"),
        ("F1", "251001/4", "-47313751/2800"),
        ("F2", "1000000", "-590625"),
        ("F3", "15992001/4", "-234391229/80"),
        ("F4", "12278016", "-208460647/100"),
    ]
    .into_iter()
    .map(|(name, s, t)| {
        let (s, t) = exact(s, t);
        (name, s, t)
    })
    .collect();
    let (lines, failures) = poles_at(provider, &points, 1e-10);
    for line in &lines {
        eprintln!("{line}");
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// The points of the old code's ORACLE2 campaign whose two-loop pieces need a path through
/// complex kinematics (cells of the singular set that no record shares; formerly refused),
/// and L001, L013 below the grid, with the full grid: `PP_HJ_QCD_BANK_DIR`, the directory of
/// the full banks.
#[test]
#[ignore = "needs the full QCD banks (PP_HJ_QCD_BANK_DIR); about 10 minutes, a thread per point"]
fn poles_cancel_at_points_reached_through_complex_kinematics() {
    let Some(dir) = std::env::var_os("PP_HJ_QCD_BANK_DIR") else {
        panic!("PP_HJ_QCD_BANK_DIR is not set");
    };
    warm_up();
    let provider = Arc::new(GridProvider::new(GridProviderOptions {
        engine: EngineOptions {
            directories: vec![PathBuf::from(dir)],
            ..EngineOptions::default()
        },
        threads: Some(1),
        ..GridProviderOptions::default()
    }));
    let exact = |s: &str, t: &str| (qcd_support::rational(s).to_f64(), qcd_support::rational(t).to_f64());
    let points: Vec<(&'static str, f64, f64)> = [
        ("B002", "1303282201/40000", "-15620160806829/2500000000000"),
        ("B003", "5052951007129/100000000", "-412958749104439119/100000000000000000"),
        ("B026", "38602226398761/100000000", "-37034786077093659656581/100000000000000000"),
        ("B029", "40052025996889/25000000", "-19828368130436075948577/12500000000000000"),
        ("B039", "38339223255145849/100000000", "-38295024024126603360930687/100000000000000000"),
        ("L009", "391739543881/25000000", "-60685165601100711/25000000000000000"),
        ("L001", "1563027544521/100000000", "-130512209653387751/100000000000000000"),
        ("L013", "98602908121/6250000", "-46696362716200269/312500000000000"),
    ]
    .into_iter()
    .map(|(name, s, t)| {
        let (s, t) = exact(s, t);
        (name, s, t)
    })
    .collect();
    let (lines, failures) = poles_at(provider.clone(), &points, 1e-10);
    for line in &lines {
        eprintln!("{line}");
    }
    assert!(failures.is_empty(), "{failures:#?}");
    // the bottom pieces at the edge points and below the grid, and the top pieces at B029,
    // L009, L013, came through complex kinematics
    let complex = provider
        .reports()
        .iter()
        .flat_map(|r| r.vectors.iter())
        .filter(|v| matches!(&v.origin, pp_hj::masters::engine::VectorOrigin::Transported { complex, .. } if !complex.is_empty()))
        .count();
    assert!(complex > 0);
}

/// The pole check on a sample of the full grid: set `PP_HJ_QCD_BANK_DIR` to the directory
/// of the full banks (`qcd-banks-v1`), optionally `PP_HJ_QCD_SAMPLE` (nodes, default 64) and
/// `PP_HJ_QCD_THREADS` (default 8). Every subprocess and piece at `mu = 62.5, 125, 500` GeV,
/// `nf = 4, 5`.
#[test]
#[ignore = "needs the full QCD banks (PP_HJ_QCD_BANK_DIR)"]
fn poles_cancel_on_a_sample_of_the_full_grid() {
    let Some(dir) = std::env::var_os("PP_HJ_QCD_BANK_DIR") else {
        eprintln!("PP_HJ_QCD_BANK_DIR is not set");
        return;
    };
    let dir = PathBuf::from(dir);
    let count: usize = std::env::var("PP_HJ_QCD_SAMPLE").ok().and_then(|v| v.parse().ok()).unwrap_or(64);
    let threads: usize = std::env::var("PP_HJ_QCD_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(8);
    warm_up();
    let provider = Arc::new(NodeProvider::from_bank_dir(&dir).unwrap());
    // the nodes of the two-loop top bank, every k-th
    let bank = pp_hj::cache::v2::BankFile::open(&dir.join("qcd-2l-top.pphj")).unwrap();
    let mt2 = qcd_support::rational("359375/12");
    let step = (bank.len() / count).max(1);
    let nodes: Vec<(f64, f64)> = (0..count.min(bank.len()))
        .map(|k| {
            let p = &bank.index[(k * step + step / 2) % bank.len()].head.point;
            ((&p[1] * &mt2).to_f64(), (&p[2] * &mt2).to_f64())
        })
        .collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        for _ in 0..threads {
            scope.spawn(|| loop {
                let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                let Some(&(s, t)) = nodes.get(i) else { break };
                let u = MH2 - s - t;
                let points = batch(s, t);
                let started = std::time::Instant::now();
                let mut worst = [0.0f64; 2];
                let mut failures = Vec::new();
                for subprocess in Subprocess::ALL {
                    for nf in [4u8, 5] {
                        let inputs = grid_inputs(nf, Scheme::MsBar, Scheme::MsBar);
                        for contribution in TWO_LOOP {
                            let two = match provider.two_loop(contribution, subprocess, &points, &inputs).map(|mut v| v.remove(0)) {
                                Ok(Ok(f)) => f,
                                other => {
                                    failures.push(format!("{s} {t} {subprocess:?} {contribution:?}: {other:?}"));
                                    continue;
                                }
                            };
                            let partner = ir::infrared_partner(contribution)
                                .map(|p| laurent(provider.as_ref(), p, subprocess, &points, &inputs));
                            for mu in [62.5, 125.0, 500.0] {
                                let log = (mu * mu / MH2).ln();
                                let op = CataniOperator::new(subprocess, s, t, u, mu, nf).unwrap();
                                let one = partner.as_ref().map(|p| orders(p, 0, 1, log));
                                let check = ir::check_poles(&orders(&two, -2, 0, log), one.as_deref(), &op);
                                for k in 0..2 {
                                    worst[k] = worst[k].max(check.relative[k]);
                                }
                                if check.relative.iter().any(|&r| !(r <= 1e-10)) {
                                    failures.push(format!("{s} {t} {subprocess:?} {contribution:?} nf {nf} mu {mu}: {:?}", check.relative));
                                }
                            }
                        }
                    }
                }
                let line = format!(
                    "sqrt(s) = {:.1} GeV, z = {:.4}: eps^-2 {:.1e}, eps^-1 {:.1e} ({:.1} s)",
                    s.sqrt(),
                    -t / (s - MH2),
                    worst[0],
                    worst[1],
                    started.elapsed().as_secs_f64()
                );
                eprintln!("{line}");
                results.lock().unwrap().push((worst, failures));
            });
        }
    });
    let results = results.into_inner().unwrap();
    let worst = results.iter().fold([0.0f64; 2], |a, (w, _)| [a[0].max(w[0]), a[1].max(w[1])]);
    let failures: Vec<&String> = results.iter().flat_map(|(_, f)| f).collect();
    eprintln!("{} nodes: worst eps^-2 {:.1e}, eps^-1 {:.1e}; {} failures", results.len(), worst[0], worst[1], failures.len());
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn the_evaluator_checks_the_poles_and_the_remainder_is_finite_part_minus_operator() {
    warm_up();
    let provider = Arc::new(NodeProvider::from_bank_dir(&subset_dir()).unwrap());
    let (s, t, u) = node(999.0, 6);
    let points = batch(s, t);
    for mu in [125.0, 300.0] {
        let options = QcdOptions { mu_r: Some(mu), ..QcdOptions::default() };
        let evaluator = QcdEvaluator::new(pp_hj::params::Parameters::new(SmInputs::pp_hj_default()).unwrap(), options)
            .unwrap()
            .with_two_loop(provider.clone())
            .with_tolerance(1e-12)
            .unwrap();
        for subprocess in Subprocess::ALL {
            for contribution in TWO_LOOP {
                let check = evaluator.infrared_poles(contribution, subprocess, &points).unwrap().remove(0).unwrap();
                assert!(check.relative[0] <= 1e-11 && check.relative[1] <= 1e-11, "{subprocess:?} {contribution:?}: {check:?}");
                // the amplitude-level remainder: eps^0 minus the operator's finite part
                let remainder = evaluator.finite_remainder(contribution, subprocess, &points, false).unwrap().remove(0).unwrap();
                let two = evaluator.form_factors(contribution, subprocess, &points, 0).unwrap().remove(0).unwrap();
                // form_factors works at the options' scale through the batch's mu (Reference)
                let expected = match ir::infrared_partner(contribution) {
                    None => two.0,
                    Some(partner) => {
                        let one: Vec<_> = (0..=2)
                            .map(|o| evaluator.form_factors(partner, subprocess, &points, o).unwrap().remove(0).unwrap())
                            .collect();
                        let op = CataniOperator::new(subprocess, s, t, u, mu, 5).unwrap();
                        let (sub, _) = op.finite_part(&one);
                        std::array::from_fn(|i| two.0[i] - sub[i])
                    }
                };
                let scale = (0..4).map(|i| norm(two.0[i])).fold(0.0, f64::max);
                let d = difference(&remainder.0, &expected);
                assert!(d.iter().all(|&x| x <= 1e-13 * scale), "{subprocess:?} {contribution:?}: {d:?}");
            }
        }
    }
}

// -------------------------------------------------------------------------------------
// The oracle's nodes N1-N4
// -------------------------------------------------------------------------------------

fn oracle_fixture() -> Value {
    read::<Value>("ir_oracle_nodes.json.gz")
}

/// A provider over the shipped DiffExp vectors of N1-N4 (`ir_node_<id>_<mass><loops>`).
fn n_provider() -> NodeProvider {
    let mut provider = NodeProvider::new();
    let p = Float::new(256);
    for id in ["N1", "N2", "N3", "N4"] {
        for (mass, tag) in [(MassLabel::Top, "top"), (MassLabel::Bottom, "bottom")] {
            for loops in [1, 2] {
                let record: DiffExpVectorRecord = read(&format!("ir_node_{id}_{tag}{loops}.json.gz"));
                provider.insert(mass, DiffExpVector::from_record(&record, &p).unwrap()).unwrap();
            }
        }
    }
    provider
}

fn number(value: &Value) -> f64 {
    value.as_f64().unwrap_or_else(|| value.as_str().unwrap().replace("*^", "e").parse().unwrap())
}

fn fraction(text: &str) -> f64 {
    match text.split_once('/') {
        Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(),
        None => text.parse().unwrap(),
    }
}

/// The oracle's form factors of a line (`[[re, im], ...]`) in pp_hj's normalisation per
/// unit Yukawa coupling.
fn from_oracle(subprocess: Subprocess, value: &Value, s: f64, t: f64, u: f64, y: f64) -> [C; 4] {
    let list = value.as_array().unwrap();
    let mut ff = [C::new(0.0, 0.0); 4];
    for (i, pair) in list.iter().enumerate() {
        ff[i] = C::new(number(&pair[0]), number(&pair[1]));
    }
    one_loop::from_plugin(subprocess, &ff, s, t, u, y)
}

fn contribution_of(name: &str) -> Contribution {
    match name {
        "yt" => Contribution::TopLoop,
        "yb" => Contribution::BottomLoop,
        other => *TWO_LOOP.iter().find(|c| c.plugin_switch() == Some(other)).unwrap(),
    }
}

/// The old code's normalisation of the two-mass masters makes its quark-channel `ytmb` and
/// `ybmt` at `eps^0` smaller than pp_hj's (GeV-unit masters) by
/// `4/3 ln(m^2/GeV^2) F1^(0) / (16 pi^2)`, `m` the Higgs-coupled loop mass (data/qcd/README.md).
fn old_he_offset(contribution: Contribution, subprocess: Subprocess) -> Option<f64> {
    if subprocess == Subprocess::GgHg {
        return None;
    }
    match contribution {
        Contribution::TopTwoLoopBottomBubble => Some(4.0 / 3.0 * MT2.ln() / (16.0 * PI2)),
        Contribution::BottomTwoLoopTopBubble => Some(4.0 / 3.0 * (MB * MB).ln() / (16.0 * PI2)),
        _ => None,
    }
}

#[test]
fn form_factors_match_the_old_worker_at_the_oracle_nodes() {
    warm_up();
    let provider = n_provider();
    let fixture = oracle_fixture();
    let mut worst: f64 = 0.0;
    let mut compared = 0usize;
    for line in fixture["lines"].as_array().unwrap() {
        let process = line["process"].as_str().unwrap();
        if process.contains('[') {
            continue; // the crossed g g > h g line: the same subprocess at (s, u)
        }
        let subprocess = Subprocess::parse(process).unwrap();
        let id = line["point"].as_str().unwrap();
        let point = &fixture["points"][id];
        let (s, t) = (fraction(point["s"].as_str().unwrap()), fraction(point["t"].as_str().unwrap()));
        let u = MH2 - s - t;
        let points = batch(s, t);
        let y = |c: Contribution| {
            let key = if c.yukawa() == Some(pp_hj::types::HeavyQuark::Top) { "yt" } else { "yb" };
            number(&line["inputs"][key])
        };
        let mut compare = |ours: &LaurentFormFactors, contribution: Contribution, order: i8, log: f64, value: &Value, offset: Option<&LaurentFormFactors>| {
            let (mut v, e) = ours.at(order, log).unwrap();
            if let (Some(one), 0) = (offset, order) {
                let x = old_he_offset(contribution, subprocess).unwrap();
                let (f1, _) = one.at(0, log).unwrap();
                for i in 0..4 {
                    v[i] = v[i] - C::new(f1[i].re * x, f1[i].im * x);
                }
            }
            let expected = from_oracle(subprocess, value, s, t, u, y(contribution));
            let scale = ours
                .coefficients
                .iter()
                .flatten()
                .flat_map(|row| row.iter().map(|z| norm(*z)))
                .fold(0.0, f64::max);
            for i in 0..subprocess.channel().form_factor_count() {
                let d = norm(v[i] - expected[i]) / scale;
                assert!(d <= 1e-12, "{id} {process} {contribution:?} eps^{order} L = {log}: {d:.2e} (bound {:.1e})", e[i] / scale);
                worst = worst.max(d);
                compared += 1;
            }
        };
        let inputs = grid_inputs(5, Scheme::MsBar, Scheme::MsBar);
        // base settings
        for (name, orders) in line["one_loop"].as_object().unwrap() {
            let c = contribution_of(name);
            let ours = laurent(&provider, c, subprocess, &points, &inputs);
            for (order, value) in orders.as_object().unwrap() {
                compare(&ours, c, order.parse().unwrap(), 0.0, value, None);
            }
        }
        for (name, orders) in line["two_loop"].as_object().unwrap() {
            let c = contribution_of(name);
            let ours = laurent(&provider, c, subprocess, &points, &inputs);
            let partner = old_he_offset(c, subprocess).map(|_| {
                let one = if c == Contribution::TopTwoLoopBottomBubble { Contribution::TopLoop } else { Contribution::BottomLoop };
                laurent(&provider, one, subprocess, &points, &inputs)
            });
            for (order, value) in orders.as_object().unwrap() {
                compare(&ours, c, order.parse().unwrap(), 0.0, value, partner.as_ref());
            }
        }
        // variations of nf and mu
        for v in line["variations"].as_array().unwrap() {
            let c = contribution_of(v["piece"].as_str().unwrap());
            let nf = v["nf"].as_u64().unwrap() as u8;
            let mu = fraction(v["mu"].as_str().unwrap());
            let inputs = grid_inputs(nf, Scheme::MsBar, Scheme::MsBar);
            let ours = laurent(&provider, c, subprocess, &points, &inputs);
            let log = (mu * mu / MH2).ln();
            let partner = old_he_offset(c, subprocess).map(|_| {
                let one = if c == Contribution::TopTwoLoopBottomBubble { Contribution::TopLoop } else { Contribution::BottomLoop };
                laurent(&provider, one, subprocess, &points, &inputs)
            });
            compare(&ours, c, v["eps_order"].as_i64().unwrap() as i8, log, &v["ff"], partner.as_ref());
        }
        // the on-shell schemes
        for v in line["schemes"].as_array().unwrap() {
            let c = contribution_of(v["piece"].as_str().unwrap());
            let scheme = |k: &str| if v[k].as_i64().unwrap() == 1 { Scheme::OnShell } else { Scheme::MsBar };
            let inputs = grid_inputs(5, scheme("Kmos"), scheme("Kyos"));
            let ours = laurent(&provider, c, subprocess, &points, &inputs);
            let partner = old_he_offset(c, subprocess).map(|_| {
                let one = if c == Contribution::TopTwoLoopBottomBubble { Contribution::TopLoop } else { Contribution::BottomLoop };
                laurent(&provider, one, subprocess, &points, &inputs)
            });
            compare(&ours, c, v["eps_order"].as_i64().unwrap() as i8, 0.0, &v["ff"], partner.as_ref());
        }
    }
    eprintln!("{compared} form factors at N1-N4, worst |difference|/scale {worst:.2e}");
    assert!(compared > 5000);
}

/// A provider of given Laurent form factors per contribution and subprocess (one point).
#[derive(Debug, Default)]
struct Fixed {
    entries: Vec<(Contribution, Subprocess, LaurentFormFactors)>,
}

impl Fixed {
    fn get(&self, contribution: Contribution, subprocess: Subprocess, points: &KinematicsBatch<f64>) -> pp_hj::Result<Vec<pp_hj::Result<LaurentFormFactors>>> {
        let f = self
            .entries
            .iter()
            .find(|(c, s, _)| *c == contribution && *s == subprocess)
            .map(|(_, _, f)| f.clone())
            .ok_or_else(|| Error::Unsupported(format!("no {contribution:?} for {subprocess:?}")))?;
        Ok((0..points.len()).map(|_| Ok(f.clone())).collect())
    }
}

impl QcdFormFactorProvider for Fixed {
    fn two_loop(&self, c: Contribution, s: Subprocess, p: &KinematicsBatch<f64>, _: &TwoLoopInputs) -> pp_hj::Result<Vec<pp_hj::Result<LaurentFormFactors>>> {
        self.get(c, s, p)
    }
    fn one_loop(&self, c: Contribution, s: Subprocess, p: &KinematicsBatch<f64>, _: &TwoLoopInputs) -> pp_hj::Result<Vec<pp_hj::Result<LaurentFormFactors>>> {
        self.get(c, s, p)
    }
}

/// Laurent form factors holding only `L^0` (to be evaluated at `mu_R = MH`).
fn constant(leading: i8, values: &[[C; 4]]) -> LaurentFormFactors {
    let zero = [C::new(0.0, 0.0); 4];
    LaurentFormFactors {
        leading_order: leading,
        coefficients: values.iter().map(|v| [*v, zero, zero]).collect(),
        errors: values.iter().map(|_| [[0.0; 4]; 3]).collect(),
    }
}

/// Every output mode at N1-N4 through the evaluator: the masters of the nodes against the
/// old worker's form factors (with GeV-unit two-mass pieces) fed in as they are.
#[test]
fn output_modes_match_the_old_worker_at_the_oracle_nodes() {
    warm_up();
    let provider: Arc<dyn QcdFormFactorProvider> = Arc::new(n_provider());
    let fixture = oracle_fixture();
    let parameters = pp_hj::params::Parameters::new(SmInputs::pp_hj_default()).unwrap();
    let terms = [
        "|top|^2",
        "|qcd1l|^2",
        "2Re(ytqcd top*)",
        "2Re((ytqcd+ytmt) top*)",
        "2Re(qcd2l qcd1l*)",
        "2Re(ybqcd bottom*)",
        "|qcd2l|^2",
    ];
    let terms: Vec<Vec<pp_hj::matrix_element::Term>> = terms.iter().map(|t| NamedTerm::parse(t).unwrap().terms().to_vec()).collect();
    let mut modes = vec![QcdOutput::FiniteRemainder];
    for a in 0..=2 {
        for b in -2..=0 {
            modes.push(QcdOutput::AmplitudeOrders { one_loop: a, two_loop: b });
        }
    }
    for k in -4..=2 {
        modes.push(QcdOutput::Laurent { order: k });
    }
    let mut worst: f64 = 0.0;
    let mut compared = 0usize;
    for line in fixture["lines"].as_array().unwrap() {
        let process = line["process"].as_str().unwrap();
        if process.contains('[') {
            continue;
        }
        let subprocess = Subprocess::parse(process).unwrap();
        let point = &fixture["points"][line["point"].as_str().unwrap()];
        let (s, t) = (fraction(point["s"].as_str().unwrap()), fraction(point["t"].as_str().unwrap()));
        let u = MH2 - s - t;
        let points = batch(s, t);
        let y = |name: &str| number(&line["inputs"][if name.starts_with("yt") { "yt" } else { "yb" }]);
        // the oracle's form factors as a provider
        let mut fixed = Fixed::default();
        let mut one_loop_values = Vec::new();
        for (name, orders) in line["one_loop"].as_object().unwrap() {
            let values: Vec<[C; 4]> = (0..=2).map(|k| from_oracle(subprocess, &orders[k.to_string()], s, t, u, y(name))).collect();
            one_loop_values.push((contribution_of(name), values.clone()));
            fixed.entries.push((contribution_of(name), subprocess, constant(0, &values)));
        }
        for (name, orders) in line["two_loop"].as_object().unwrap() {
            let c = contribution_of(name);
            let mut values: Vec<[C; 4]> = (-2..=0).map(|k: i8| from_oracle(subprocess, &orders[k.to_string()], s, t, u, y(name))).collect();
            if let Some(x) = old_he_offset(c, subprocess) {
                let one = if c == Contribution::TopTwoLoopBottomBubble { Contribution::TopLoop } else { Contribution::BottomLoop };
                let f1 = one_loop_values.iter().find(|(o, _)| *o == one).unwrap().1[0];
                for i in 0..4 {
                    values[2][i] = values[2][i] + C::new(f1[i].re * x, f1[i].im * x);
                }
            }
            fixed.entries.push((c, subprocess, constant(-2, &values)));
        }
        let fixed: Arc<dyn QcdFormFactorProvider> = Arc::new(fixed);
        for &output in &modes {
            let options = QcdOptions { output, ..QcdOptions::default() };
            let evaluate = |source: &Arc<dyn QcdFormFactorProvider>, term: &[pp_hj::matrix_element::Term]| {
                QcdEvaluator::new(parameters.clone(), options)
                    .unwrap()
                    .with_two_loop(source.clone())
                    .with_tolerance(1e-13)
                    .unwrap()
                    .evaluate(subprocess, term, &points, AlphaS::Reference, RenormalisationScale::Reference, HelicitySelection::Summed)
            };
            for term in &terms {
                let ours = evaluate(&provider, term);
                let theirs = evaluate(&fixed, term);
                match (ours, theirs) {
                    (Ok(a), Ok(b)) => {
                        let sum = |e: &pp_hj::qcd::QcdEvaluation, v: &Vec<Vec<f64>>| -> f64 { let _ = e; v.iter().map(|x| x[0]).sum() };
                        let (x, y) = (sum(&a, &a.values), sum(&b, &b.values));
                        assert!(a.failures[0].is_none() && b.failures[0].is_none(), "{process} {output:?}: {:?} {:?}", a.failures, b.failures);
                        let scale = sum(&a, &a.scales).max(1e-300);
                        let d = (x - y).abs() / scale;
                        assert!(d <= 1e-10, "{process} {output:?} {}: {x:e} vs {y:e} ({d:.2e})", pp_hj::calculator::terms::term_name(&term[0]));
                        worst = worst.max(d);
                        compared += 1;
                    }
                    (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind(), "{a} / {b}"),
                    (a, b) => panic!("{process} {output:?}: {a:?} against {b:?}"),
                }
            }
        }
    }
    eprintln!("{compared} squared values at N1-N4, worst |difference|/scale {worst:.2e}");
}

// -------------------------------------------------------------------------------------
// The validation point of pphj_validation_results.txt
// -------------------------------------------------------------------------------------

/// The momenta of the validation point (MadGraph order).
const VALIDATION_MOMENTA: [f64; 16] = [
    0.50000000000000000E+03, 0.0, 0.0, 0.50000000000000000E+03,
    0.50000000000000000E+03, 0.0, 0.0, -0.50000000000000000E+03,
    0.50781249999999989E+03, 0.10919109249939791E+03, 0.43788030840236956E+03, -0.19643491540070883E+03,
    0.49218750000000011E+03, -0.10919109249939793E+03, -0.43788030840236962E+03, 0.19643491540070877E+03,
];

/// The old worker's masters at the validation point (top at `MT = 173.0547`, bottom at 4.2).
fn validation_provider() -> NodeProvider {
    let mut provider = NodeProvider::new();
    let p = Float::new(256);
    for (mass, one, two) in [
        (MassLabel::Top, "cache_1L_423f.json.gz", "cache_2L_423f.json.gz"),
        (MassLabel::Bottom, "cache_1L_2d6b.json.gz", "cache_2L_2d6b.json.gz"),
    ] {
        for file in [one, two] {
            let record: DiffExpVectorRecord = read(file);
            provider.insert(mass, DiffExpVector::from_record(&record, &p).unwrap()).unwrap();
        }
    }
    provider
}

fn validation_calculator(output: QcdOutput) -> (Calculator, Points) {
    let inputs = SmInputs::from_decimals(["132.2319", "1.16639e-5", "91.1876", "125", "173.0547", "173.0547", "0.118"])
        .unwrap()
        .with_bottom("4.2", "4.2")
        .unwrap();
    let calculator = Calculator::builder()
        .inputs(inputs)
        .qcd_options(QcdOptions { output, ..QcdOptions::default() })
        .qcd_two_loop(Arc::new(validation_provider()))
        .precision_target(1e-12)
        .default_banks(false)
        .build()
        .unwrap();
    let points = calculator.momenta(&VALIDATION_MOMENTA).unwrap();
    (calculator, points)
}

fn value(calculator: &Calculator, subprocess: Subprocess, term: &str, points: &Points) -> f64 {
    calculator
        .evaluate_subprocess(
            subprocess,
            &[NamedTerm::parse(term).unwrap()],
            points,
            AlphaS::Reference,
            RenormalisationScale::Reference,
            HelicitySelection::Summed,
        )
        .unwrap_or_else(|e| panic!("{term} {subprocess:?}: {e}"))[0][0]
}

const VALIDATION: [(Subprocess, f64, f64); 4] = [
    (Subprocess::GgHg, 1.1760899905579926E-003, -6.5051125360046573E-005),
    (Subprocess::QQbarHg, 7.6556204223734661E-005, -3.8986824946822173E-005),
    (Subprocess::QgHq, 2.9512722165391040E-004, 6.9332482079887978E-005),
    (Subprocess::GqHq, 4.8478304668049021E-005, 1.6113997560826668E-005),
];

#[test]
fn the_printed_validation_numbers_are_reproduced() {
    warm_up();
    let (calculator, points) = validation_calculator(QcdOutput::default());
    for (subprocess, one, two) in VALIDATION {
        let x = value(&calculator, subprocess, "|top|^2", &points);
        let y = value(&calculator, subprocess, "2Re((ytqcd+ytmt) top*)", &points);
        eprintln!("{subprocess:?}: one loop {:+.2e}, two loops {:+.2e}", x / one - 1.0, y / two - 1.0);
        assert!((x / one - 1.0).abs() < 1e-13, "{subprocess:?}: {x:e} vs {one:e}");
        assert!((y / two - 1.0).abs() < 1e-12, "{subprocess:?}: {y:e} vs {two:e}");
    }
    // README's |A2|^2 of g g > H g
    let z = value(&calculator, Subprocess::GgHg, "|ytqcd+ytmt|^2", &points);
    assert!((z / 3.1475112000507670e-05 - 1.0).abs() < 1e-12, "{z:e}");
}

/// The oracle's squared values at the validation point (A1 = top, A2 = ytqcd + ytmt).
const LAURENT: [(Subprocess, [f64; 3]); 4] = [
    (Subprocess::GgHg, [-0.00019878572872033358, 0.000125049761277728, -7.754150910524302e-05]),
    (Subprocess::QQbarHg, [-8.14723414769313e-06, 8.118111817497823e-06, -4.259614285766829e-05]),
    (Subprocess::QgHq, [-3.140791269046593e-05, 2.855870302200811e-05, 7.835660144742747e-05]),
    (Subprocess::GqHq, [-5.15913900406454e-06, 4.621391424012122e-06, 1.5066400372413541e-05]),
];

#[test]
fn laurent_coefficients_and_remainder_at_the_validation_point() {
    warm_up();
    for (subprocess, expected) in LAURENT {
        for (k, reference) in (-2..=0).zip(expected) {
            let (calculator, points) = validation_calculator(QcdOutput::Laurent { order: k });
            let x = value(&calculator, subprocess, "2Re((ytqcd+ytmt) top*)", &points);
            assert!((x / reference - 1.0).abs() < 1e-11, "{subprocess:?} eps^{k}: {x:e} vs {reference:e}");
        }
        // the remainder: [2Re <A1|A2>]_0 - [2Re <A1|Ihat|A1>]_0 / (8 pi^2), the second from a
        // two-loop amplitude that is exactly Ihat A1 / (8 pi^2) at eps^-2..0
        let (calculator, points) = validation_calculator(QcdOutput::FiniteRemainder);
        let remainder = value(&calculator, subprocess, "2Re((ytqcd+ytmt) top*)", &points);
        let laurent0 = LAURENT.iter().find(|(s, _)| *s == subprocess).unwrap().1[2];
        let evaluator = calculator.qcd_evaluator().unwrap();
        let batch = calculator.kinematics(&points).unwrap().closed().into_owned();
        let one: Vec<ir::Amplitude> = (0..=2)
            .map(|o| evaluator.form_factors(Contribution::TopLoop, subprocess, &batch, o).unwrap().remove(0).unwrap())
            .collect();
        let k = batch.get(0);
        let op = CataniOperator::new(subprocess, k.s, k.t, k.u, 125.0, 5).unwrap();
        let [p2, p1] = op.poles(&one);
        let (p0, _) = op.finite_part(&one);
        let mut fixed = Fixed::default();
        fixed.entries.push((Contribution::TopTwoLoopQcd, subprocess, constant(-2, &[p2.0, p1.0, p0])));
        fixed.entries.push((Contribution::TopLoop, subprocess, constant(0, &[one[0].0, one[1].0, one[2].0])));
        let laurent = QcdEvaluator::new(calculator.parameters().clone(), QcdOptions { output: QcdOutput::Laurent { order: 0 }, ..QcdOptions::default() })
            .unwrap()
            .with_two_loop(Arc::new(fixed))
            .evaluate(
                subprocess,
                NamedTerm::parse("2Re(ytqcd top*)").unwrap().terms(),
                &batch,
                AlphaS::Reference,
                RenormalisationScale::Reference,
                HelicitySelection::Summed,
            )
            .unwrap();
        let subtraction = laurent.values[0][0];
        let expected = laurent0 - subtraction;
        eprintln!("{subprocess:?}: remainder {remainder:e}, [2Re A2 A1*]_0 {laurent0:e}, subtraction {subtraction:e}");
        assert!((remainder - expected).abs() <= 1e-10 * laurent0.abs().max(subtraction.abs()), "{remainder:e} vs {expected:e}");
    }
}

#[test]
fn gg_one_loop_beyond_eps0_from_the_masters() {
    warm_up();
    // the validation point: the old worker's one-loop gg form factors at eps^1, eps^2
    let fixture = read::<Value>("oracle_validation_topbottom.json.gz");
    let (calculator, points) = validation_calculator(QcdOutput::default());
    let gg = fixture["processes"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["process"].as_str() == Some("g g > h g"))
        .unwrap();
    let mut worst: f64 = 0.0;
    for (name, contribution) in [("yt", Contribution::TopLoop), ("yb", Contribution::BottomLoop)] {
        let scale = (0..=2)
            .flat_map(|k| gg["form_factors"]["one_loop"][name][k.to_string()].as_array().unwrap().iter().map(|p| number(&p[0]).hypot(number(&p[1]))).collect::<Vec<_>>())
            .fold(0.0, f64::max);
        for order in 0..=2 {
            let ours = calculator.qcd_form_factors(contribution, Subprocess::GgHg, &points, order, true).unwrap();
            assert!(ours.failures[0].is_none(), "{:?}", ours.failures);
            let expected = gg["form_factors"]["one_loop"][name][order.to_string()].as_array().unwrap();
            for (i, pair) in expected.iter().enumerate() {
                let d = norm(ours.values[0][i] - C::new(number(&pair[0]), number(&pair[1]))) / scale;
                worst = worst.max(d);
                assert!(d < 1e-12, "{name} eps^{order} FF{}: {d:.2e}", i + 1);
            }
        }
    }
    eprintln!("g g > H g one loop at the validation point: worst {worst:.2e}");
    // a grid node of the subset (crossed: the plugin's reference point is at t, the bank
    // holds the point at u), against the plugin's own one-loop form factors
    let provider = NodeProvider::from_bank_dir(&subset_dir()).unwrap();
    let reference: Value = serde_json::from_str(include_str!("qcd_data/one_loop_reference.json")).unwrap();
    let point = reference.as_array().unwrap().iter().find(|p| p["s"].as_str() == Some("998001")).unwrap();
    let (s, t) = (fraction(point["s"].as_str().unwrap()), fraction(point["t"].as_str().unwrap()));
    let u = MH2 - s - t;
    let points = batch(s, t);
    for (set, subprocess) in [("gghg", Subprocess::GgHg), ("qqhg1", Subprocess::QQbarHg), ("qqhg2", Subprocess::QgHq), ("qqhg3", Subprocess::QbargHqbar)] {
        for (part, contribution) in [("yt", Contribution::TopLoop), ("yb", Contribution::BottomLoop)] {
            let f = laurent(&provider, contribution, subprocess, &points, &grid_inputs(5, Scheme::MsBar, Scheme::MsBar));
            for mu in [125.0, 250.0] {
                for order in 0..=2 {
                    let (v, _) = f.at(order, (mu * mu / MH2).ln()).unwrap();
                    let plugin = one_loop::to_plugin(subprocess, &v, s, t, u, 1.0);
                    let key = format!("{set}|topbottom|{part}|mu{mu}|eps{order}");
                    for (i, pair) in point[&key].as_array().unwrap().iter().enumerate() {
                        let expected = C::new(number(&pair[0]), number(&pair[1]));
                        let d = norm(plugin[i] - expected) / norm(expected).max(1e-30);
                        assert!(d < 1e-12, "{key} FF{}: {d:.2e}", i + 1);
                    }
                }
            }
        }
    }
}

// -------------------------------------------------------------------------------------
// Scale dependence, schemes and the scale of the masses
// -------------------------------------------------------------------------------------

/// `m d/dm` of the one-loop form factors at `eps^0` (fixed Yukawa coupling) by a Richardson
/// extrapolation of central differences.
fn mass_derivative(contribution: Contribution, subprocess: Subprocess, s: f64, t: f64, u: f64) -> [C; 4] {
    let at = |factor: f64| {
        let mut inputs = OneLoopInputs { mh2: MH2, mt: MT2.sqrt(), mb: MB, yt: 1.0, yb: 1.0, mu_r: 125.0 };
        if contribution == Contribution::TopLoop {
            inputs.mt *= factor;
        } else {
            inputs.mb *= factor;
        }
        one_loop::form_factors_to_tolerance(contribution, subprocess, s, t, u, &inputs, 0, 1e-13).unwrap().0[0].values
    };
    let central = |h: f64| -> [C; 4] {
        let (a, b) = (at(1.0 + h), at(1.0 - h));
        std::array::from_fn(|i| C::new((a[i].re - b[i].re) / (2.0 * h), (a[i].im - b[i].im) / (2.0 * h)))
    };
    let (d1, d2) = (central(2e-3), central(1e-3));
    std::array::from_fn(|i| C::new((4.0 * d2[i].re - d1[i].re) / 3.0, (4.0 * d2[i].im - d1[i].im) / 3.0))
}

/// The derivative in `L` of a Laurent coefficient at `L` (from its polynomial).
fn slope(f: &LaurentFormFactors, order: i8, log: f64) -> [C; 4] {
    let k = (order - f.leading_order) as usize;
    let row = &f.coefficients[k];
    std::array::from_fn(|i| C::new(row[1][i].re + 2.0 * row[2][i].re * log, row[1][i].im + 2.0 * row[2][i].im * log))
}

#[test]
fn scale_dependence_follows_the_renormalisation_group() {
    warm_up();
    let provider = NodeProvider::from_bank_dir(&subset_dir()).unwrap();
    let cf = 4.0 / 3.0;
    let mut worst = [0.0f64; 4];
    for (sqrt_s, m) in [(999.0, 7), (132.0, 20), (3009.0, 10)] {
        let (s, t, u) = node(sqrt_s, m);
        let points = batch(s, t);
        for subprocess in [Subprocess::GgHg, Subprocess::QQbarHg, Subprocess::QgHq, Subprocess::GqbarHqbar] {
            for (piece, partner) in [(Contribution::TopTwoLoopQcd, Contribution::TopLoop), (Contribution::BottomTwoLoopQcd, Contribution::BottomLoop)] {
                for nf in [4u8, 5] {
                    let f = |mass, yukawa| laurent(&provider, piece, subprocess, &points, &grid_inputs(nf, mass, yukawa));
                    let one = laurent(&provider, partner, subprocess, &points, &grid_inputs(nf, Scheme::MsBar, Scheme::MsBar));
                    let (os, ms) = (f(Scheme::OnShell, Scheme::OnShell), f(Scheme::MsBar, Scheme::MsBar));
                    let mass_only = f(Scheme::OnShell, Scheme::MsBar);
                    let derivative = mass_derivative(partner, subprocess, s, t, u);
                    let beta = ir::beta0(nf);
                    let m2 = if partner == Contribution::TopLoop { MT2 } else { MB * MB };
                    for log in [-1.0, 0.0, 1.5] {
                        let (f1, _) = one.at(0, log).unwrap();
                        let scale = (-2..=0).map(|o| (0..4).map(|i| norm(ms.at(o, log).unwrap().0[i])).fold(0.0, f64::max)).fold(0.0, f64::max);
                        let check = |label: &str, got: [C; 4], want: [C; 4], slot: usize, worst: &mut [f64; 4]| {
                            let d = difference(&got, &want).iter().fold(0.0f64, |a, &b| a.max(b)) / scale;
                            worst[slot] = worst[slot].max(d);
                            assert!(d < 1e-10, "{sqrt_s}_{m} {subprocess:?} {piece:?} nf {nf} L {log} {label}: {d:.2e}");
                        };
                        // d/dL eps^-2 = 0, d/dL eps^-1 = 2 eps^-2 (every scheme)
                        for f in [&os, &ms] {
                            check("eps^-2", slope(f, -2, log), [C::new(0.0, 0.0); 4], 0, &mut worst);
                            let (p2, _) = f.at(-2, log).unwrap();
                            check("eps^-1", slope(f, -1, log), std::array::from_fn(|i| C::new(2.0 * p2[i].re, 2.0 * p2[i].im)), 0, &mut worst);
                        }
                        // on shell: d/dL eps^0 = 2 eps^-1 + 3/2 beta0 F1 / (16 pi^2)
                        let (q1, _) = os.at(-1, log).unwrap();
                        let a = 1.5 * beta / (16.0 * PI2);
                        check("on-shell eps^0", slope(&os, 0, log), std::array::from_fn(|i| C::new(2.0 * q1[i].re + a * f1[i].re, 2.0 * q1[i].im + a * f1[i].im)), 1, &mut worst);
                        // MSbar Yukawa: + 3 C_F F1 / (16 pi^2); MSbar mass: + 3 C_F m dF1/dm / (16 pi^2)
                        let (r1, _) = mass_only.at(-1, log).unwrap();
                        let b = a + 3.0 * cf / (16.0 * PI2);
                        check("MSbar Yukawa eps^0", slope(&mass_only, 0, log), std::array::from_fn(|i| C::new(2.0 * r1[i].re + b * f1[i].re, 2.0 * r1[i].im + b * f1[i].im)), 2, &mut worst);
                        let (m1, _) = ms.at(-1, log).unwrap();
                        let c = 3.0 * cf / (16.0 * PI2);
                        let want: [C; 4] = std::array::from_fn(|i| {
                            C::new(2.0 * m1[i].re + b * f1[i].re + c * derivative[i].re, 2.0 * m1[i].im + b * f1[i].im + c * derivative[i].im)
                        });
                        let d = difference(&slope(&ms, 0, log), &want).iter().fold(0.0f64, |a, &b| a.max(b)) / scale;
                        worst[3] = worst[3].max(d);
                        // the mass derivative by differences: 1e-8
                        assert!(d < 1e-7, "{sqrt_s}_{m} {subprocess:?} {piece:?} nf {nf} L {log} MSbar mass: {d:.2e}");
                        // the Yukawa counterterm: F2[on-shell y] - F2[MSbar y] = -C_F (4 + 3 ln(mu^2/m^2)) F1 / (16 pi^2)
                        let (x, _) = os.at(0, log).unwrap();
                        let (z, _) = mass_only.at(0, log).unwrap();
                        let lm = log + (MH2 / m2).ln();
                        let k = -cf * (4.0 + 3.0 * lm) / (16.0 * PI2);
                        check("Yukawa counterterm", std::array::from_fn(|i| x[i] - z[i]), std::array::from_fn(|i| C::new(k * f1[i].re, k * f1[i].im)), 2, &mut worst);
                        // the mass counterterm: F2[on-shell m] - F2[MSbar m] = -C_F (4 + 3 ln(mu^2/m^2)) m dF1/dm / (16 pi^2)
                        let (w, _) = ms.at(0, log).unwrap();
                        let want: [C; 4] = std::array::from_fn(|i| C::new(k * derivative[i].re, k * derivative[i].im));
                        let d = difference(&std::array::from_fn(|i| z[i] - w[i]), &want).iter().fold(0.0f64, |a, &b| a.max(b)) / scale;
                        worst[3] = worst[3].max(d);
                        assert!(d < 1e-7, "{sqrt_s}_{m} {subprocess:?} {piece:?} nf {nf} mass counterterm: {d:.2e}");
                    }
                }
            }
        }
    }
    eprintln!("RGE: poles {:.1e}, on-shell {:.1e}, MSbar Yukawa {:.1e}, MSbar mass {:.1e}", worst[0], worst[1], worst[2], worst[3]);
}

#[test]
fn a_separate_scale_of_the_masses() {
    warm_up();
    let provider: Arc<dyn QcdFormFactorProvider> = Arc::new(NodeProvider::from_bank_dir(&subset_dir()).unwrap());
    let parameters = pp_hj::params::Parameters::new(SmInputs::pp_hj_default()).unwrap();
    let (s, t, _) = node(1002.0, 6);
    let points = batch(s, t);
    let form_factors = |options: QcdOptions, contribution: Contribution, subprocess: Subprocess| {
        QcdEvaluator::new(parameters.clone(), options)
            .unwrap()
            .with_two_loop(provider.clone())
            .form_factors(contribution, subprocess, &points, 0)
            .unwrap()
            .remove(0)
            .unwrap()
            .0
    };
    for subprocess in [Subprocess::GgHg, Subprocess::QgHq] {
        for contribution in [Contribution::TopTwoLoopQcd, Contribution::BottomTwoLoopQcd, Contribution::TopTwoLoopTopBubble] {
            for (mu_r, mu_m) in [(125.0, 125.0), (250.0, 62.5), (62.5, 400.0)] {
                for (mass, yukawa) in [(Scheme::MsBar, Scheme::MsBar), (Scheme::OnShell, Scheme::MsBar), (Scheme::MsBar, Scheme::OnShell), (Scheme::OnShell, Scheme::OnShell)] {
                    let base = QcdOptions { mu_r: Some(mu_r), mass_scheme: mass, yukawa_scheme: yukawa, ..QcdOptions::default() };
                    let split = form_factors(QcdOptions { mu_m: Some(mu_m), ..base }, contribution, subprocess);
                    // F2(mu_r, mu_m) = F2_OS(mu_r) - [F2_OS - F2_schemes](mu_m)
                    let on_shell = |mu| form_factors(QcdOptions { mu_r: Some(mu), mass_scheme: Scheme::OnShell, yukawa_scheme: Scheme::OnShell, ..base }, contribution, subprocess);
                    let schemes = |mu| form_factors(QcdOptions { mu_r: Some(mu), ..base }, contribution, subprocess);
                    let expected: [C; 4] = if ir::infrared_partner(contribution).is_some() {
                        let (a, b, c) = (on_shell(mu_r), on_shell(mu_m), schemes(mu_m));
                        std::array::from_fn(|i| a[i] - (b[i] - c[i]))
                    } else {
                        schemes(mu_r)
                    };
                    let scale = (0..4).map(|i| norm(expected[i])).fold(0.0, f64::max);
                    let d = difference(&split, &expected).iter().fold(0.0f64, |a, &b| a.max(b)) / scale;
                    assert!(d < 1e-12, "{subprocess:?} {contribution:?} mu_r {mu_r} mu_m {mu_m} {mass:?}/{yukawa:?}: {d:.2e}");
                    if mu_m == mu_r {
                        let same = form_factors(base, contribution, subprocess);
                        assert_eq!(same, split);
                    }
                }
            }
        }
    }
}

// -------------------------------------------------------------------------------------
// Output modes through the calculator
// -------------------------------------------------------------------------------------

#[test]
fn output_modes_through_the_calculator() {
    warm_up();
    let provider = Arc::new(NodeProvider::from_bank_dir(&subset_dir()).unwrap());
    let build = |output: QcdOutput| {
        Calculator::builder()
            .qcd_options(QcdOptions { output, ..QcdOptions::default() })
            .qcd_two_loop(provider.clone())
            .default_banks(false)
            .build()
            .unwrap()
    };
    let (s1, t1, _) = node(1005.0, 5);
    let (s2, t2, _) = node(3012.0, 10);
    for subprocess in Subprocess::ALL {
        let laurent: Vec<Calculator> = (-2..=0).map(|k| build(QcdOutput::Laurent { order: k })).collect();
        let points = laurent[0].invariants(vec![s1, s2], vec![t1, t2]).unwrap();
        let eval = |c: &Calculator, term: &str| -> pp_hj::Result<Vec<f64>> {
            c.evaluate_subprocess(subprocess, &[NamedTerm::parse(term).unwrap()], &points, AlphaS::Reference, RenormalisationScale::Reference, HelicitySelection::Summed)
                .map(|mut v| v.remove(0))
        };
        // [2Re(A2 A1*)]_k = sum_j orders:j,k-j
        for (k, calculator) in (-2..=0).zip(&laurent) {
            let total = eval(calculator, "2Re(qcd2l qcd1l*)").unwrap();
            let mut sum = vec![0.0; 2];
            for j in 0..=(k + 2).min(2) {
                let orders = eval(&build(QcdOutput::AmplitudeOrders { one_loop: j, two_loop: k - j }), "2Re(qcd2l qcd1l*)").unwrap();
                for p in 0..2 {
                    sum[p] += orders[p];
                }
            }
            for p in 0..2 {
                assert!((total[p] - sum[p]).abs() <= 1e-12 * total[p].abs().max(sum[p].abs()), "{subprocess:?} eps^{k}: {} vs {}", total[p], sum[p]);
            }
        }
        // one-loop squares beyond eps^0, including g g > H g (masters of the bank)
        for k in 0..=2 {
            assert!(eval(&build(QcdOutput::Laurent { order: k }), "|qcd1l|^2").unwrap().iter().all(|x| x.is_finite()));
        }
        assert!(eval(&build(QcdOutput::Laurent { order: 3 }), "|top|^2").is_err());
        assert!(eval(&build(QcdOutput::Laurent { order: 1 }), "2Re(ytqcd top*)").is_err());
        assert!(eval(&build(QcdOutput::Laurent { order: -1 }), "|ytqcd|^2").is_err());
        assert!(eval(&build(QcdOutput::Laurent { order: -2 }), "|ytqcd|^2").is_ok());
        // the finite remainder
        let remainder = build(QcdOutput::FiniteRemainder);
        let a = eval(&remainder, "2Re(qcd2l qcd1l*)").unwrap();
        let b = eval(&remainder, "2Re(ytqcd top*) + 2Re(ytqcd bottom*) + 2Re((ytmt+ytmb) qcd1l*) + 2Re((ybqcd+ybmb+ybmt) qcd1l*)").unwrap();
        for p in 0..2 {
            assert!((a[p] - b[p]).abs() <= 1e-12 * a[p].abs(), "{subprocess:?}: {} vs {}", a[p], b[p]);
        }
        assert_eq!(eval(&remainder, "|top|^2").unwrap(), eval(&build(QcdOutput::default()), "|top|^2").unwrap());
        let bubbles = eval(&remainder, "2Re((ytmt+ytmb+ybmb+ybmt) qcd1l*)").unwrap();
        assert_eq!(bubbles, eval(&build(QcdOutput::default()), "2Re((ytmt+ytmb+ybmb+ybmt) qcd1l*)").unwrap());
        for term in ["|ytqcd|^2", "2Re(ytqcd ytmt*)", "|qcd1l+qcd2l|^2"] {
            let error = eval(&remainder, term).unwrap_err();
            assert!(matches!(error, Error::Unsupported(_)) && error.to_string().contains("not defined"), "{term}: {error}");
        }
        // the amplitude-level remainder in the plugin's normalisation equals pp_hj's converted
        let pp = remainder.qcd_finite_remainder(Contribution::TopTwoLoopQcd, subprocess, &points, false).unwrap();
        let plugin = remainder.qcd_finite_remainder(Contribution::TopTwoLoopQcd, subprocess, &points, true).unwrap();
        assert!(pp.failures.iter().chain(&plugin.failures).all(Option::is_none));
        let y = remainder.parameters().values().yt;
        for p in 0..2 {
            let (s, t) = ([s1, s2][p], [t1, t2][p]);
            let back = one_loop::from_plugin(subprocess, &plugin.values[p], s, t, MH2 - s - t, y);
            let scale = (0..4).map(|i| norm(pp.values[p][i])).fold(0.0, f64::max);
            assert!(difference(&back, &pp.values[p]).iter().all(|&d| d <= 1e-12 * scale));
        }
    }
}

#[test]
fn schemes_per_quark() {
    warm_up();
    let provider: Arc<dyn QcdFormFactorProvider> = Arc::new(NodeProvider::from_bank_dir(&subset_dir()).unwrap());
    let parameters = pp_hj::params::Parameters::new(SmInputs::pp_hj_default()).unwrap();
    let (s, t, _) = node(999.0, 5);
    let points = batch(s, t);
    let form_factors = |options: QcdOptions, contribution: Contribution| {
        QcdEvaluator::new(parameters.clone(), options)
            .unwrap()
            .with_two_loop(provider.clone())
            .form_factors(contribution, Subprocess::QgHq, &points, 0)
            .unwrap()
            .remove(0)
            .unwrap()
            .0
    };
    // the top on shell, the bottom MSbar (mass and Yukawa coupling)
    let mixed = QcdOptions {
        mass_scheme: Scheme::OnShell,
        yukawa_scheme: Scheme::OnShell,
        bottom_mass_scheme: Some(Scheme::MsBar),
        bottom_yukawa_scheme: Some(Scheme::MsBar),
        ..QcdOptions::default()
    };
    let on_shell = QcdOptions { mass_scheme: Scheme::OnShell, yukawa_scheme: Scheme::OnShell, ..QcdOptions::default() };
    let msbar = QcdOptions::default();
    assert_eq!(form_factors(mixed, Contribution::TopTwoLoopQcd), form_factors(on_shell, Contribution::TopTwoLoopQcd));
    assert_eq!(form_factors(mixed, Contribution::BottomTwoLoopQcd), form_factors(msbar, Contribution::BottomTwoLoopQcd));
    assert_ne!(form_factors(msbar, Contribution::TopTwoLoopQcd), form_factors(on_shell, Contribution::TopTwoLoopQcd));
    // the closed-loop pieces do not depend on the schemes
    assert_eq!(form_factors(mixed, Contribution::TopTwoLoopBottomBubble), form_factors(msbar, Contribution::TopTwoLoopBottomBubble));
    assert_eq!(mixed.scheme_label(false), "top on-shell, bottom msbar");
}
