//! The two-loop QCD provider ([`pp_hj::qcd::grid_provider::GridProvider`]) and its master
//! engine ([`pp_hj::masters::engine`]), on the shipped subset of the QCD banks
//! (`data/cache/qcd`):
//!
//! * the two-loop pieces at bank nodes, for every subprocess, without a transport;
//! * pruning (top pieces never touch the bottom banks), the caches, the Bose-symmetric
//!   orientation of `g g > H g`, crossing and charge conjugation of the squares;
//! * refusals: `t = u`, the region policies, the singular loci, cells without records;
//! * plans for any mass ratio (the validation card's top mass is off the grid);
//! * one-loop transports through the engine against stored neighbours, with the error
//!   model;
//! * the one-loop `g g > H g` to `eps^2` from transported one-loop masters at the
//!   validation point, against the old worker (`validation_point_one_loop.json`).
//!
//! Two-loop transports take minutes on RustFlow's general route; those tests are ignored
//! and run with
//! `cargo test --release -p pp_hj --test qcd_provider -- --ignored --test-threads 2`.
//!
//! Without a Symbolica licence the bodies run on one shared thread ([`symbolic`]).

use std::path::PathBuf;
use std::sync::mpsc;
use std::sync::{Arc, OnceLock};

use pp_hj::cache::v2::BankFile;
use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;
use pp_hj::masters::engine::{EngineOptions, MasterEngine, RegionPolicy, VectorRequest};
use pp_hj::masters::release::{grid_point, write_subset};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::one_loop;
use pp_hj::qcd::provider::{QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{QcdOptions, RenormalisationScale, Scheme, Subprocess};
use pp_hj::symbolica::domains::float::{Complex, RealLike};
use pp_hj::symbolica::domains::rational::Rational;
use pp_hj::{Contribution, Error, ErrorKind};
use serde_json::Value;

type Job = Box<dyn FnOnce() + Send>;

/// Run a test body directly with a licence, else on one long-lived thread that owns
/// Symbolica's restricted state for every test of this binary.
fn symbolic<R: Send + 'static>(body: impl FnOnce() -> R + Send + 'static) -> R {
    if pp_hj::symbolic_guard::is_licensed() {
        return body();
    }
    static WORKER: OnceLock<std::sync::Mutex<mpsc::Sender<Job>>> = OnceLock::new();
    let worker = WORKER.get_or_init(|| {
        let (sender, receiver) = mpsc::channel::<Job>();
        std::thread::Builder::new()
            .name("symbolica".into())
            .spawn(move || {
                for job in receiver {
                    job();
                }
            })
            .expect("the Symbolica thread of the tests");
        std::sync::Mutex::new(sender)
    });
    let (sender, receiver) = mpsc::channel();
    worker
        .lock()
        .unwrap()
        .send(Box::new(move || {
            let _ = sender.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(body)));
        }))
        .expect("the Symbolica thread of the tests is running");
    match receiver.recv().expect("the test body reports back") {
        Ok(value) => value,
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

const MH2: f64 = 15625.0;

/// The shipped subset of the QCD banks.
fn shipped() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd")
}

/// Engine options over the shipped subset only (not `$PP_HJ_CACHE_DIR`).
fn subset_engine(region: RegionPolicy) -> EngineOptions {
    EngineOptions {
        directories: vec![shipped()],
        region,
        ..EngineOptions::default()
    }
}

fn provider_with(region: RegionPolicy) -> GridProvider {
    GridProvider::new(GridProviderOptions {
        engine: subset_engine(region),
        ..GridProviderOptions::default()
    })
}

/// One provider for the tests that may share routes and caches.
fn shared() -> Arc<GridProvider> {
    static PROVIDER: OnceLock<Arc<GridProvider>> = OnceLock::new();
    PROVIDER.get_or_init(|| Arc::new(provider_with(RegionPolicy::Anywhere))).clone()
}

/// `(s, t)` in GeV^2 of the grid node `sqrt(s)`, angle index `m` (binary64).
fn node(sqrt_s: u32, m: u32) -> (f64, f64) {
    let s = f64::from(sqrt_s * sqrt_s);
    let z = f64::from(7 + 66 * m) / 1400.0;
    (s, -z * (s - MH2))
}

/// The inputs at the grid masses (`MH = 125`, `MT^2 = 359375/12`, `MB = 4.2`).
fn grid_inputs() -> TwoLoopInputs {
    TwoLoopInputs {
        mh2: MH2,
        mt: (359375.0f64 / 12.0).sqrt(),
        mb: 4.2,
        yt: 1.0,
        yb: 1.0,
        nf: 5,
        mass_scheme: Scheme::MsBar,
        yukawa_scheme: Scheme::MsBar,
        top_on_grid: true,
        bottom_on_grid: true,
    }
}

fn batch(points: &[(f64, f64)]) -> KinematicsBatch<f64> {
    KinematicsBatch::from_s_t(points.iter().map(|p| p.0).collect(), points.iter().map(|p| p.1).collect(), MH2).unwrap()
}

/// A calculator at the grid masses with the shipped subset only and the given region.
fn calculator(region: RegionPolicy) -> Calculator {
    let provider = Arc::new(provider_with(region));
    Calculator::builder().qcd_two_loop(provider).build().unwrap()
}

fn squared(calculator: &Calculator, subprocess: Subprocess, term: &str, points: &[(f64, f64)]) -> pp_hj::Result<Vec<f64>> {
    let points = calculator.invariants(points.iter().map(|p| p.0).collect(), points.iter().map(|p| p.1).collect())?;
    let values = calculator.evaluate_subprocess(
        subprocess,
        &[NamedTerm::parse(term)?],
        &points,
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    )?;
    Ok(values.into_iter().next().unwrap())
}

#[test]
fn two_loop_pieces_at_nodes_need_no_transport() {
    symbolic(|| {
        let provider = Arc::new(provider_with(RegionPolicy::NodesOnly));
        let calculator = Calculator::builder().qcd_two_loop(provider.clone()).build().unwrap();
        // two nodes of the subset: next to the validation point, and a high-energy line
        let points = [node(999, 6), node(3009, 10)];
        for subprocess in Subprocess::ALL {
            let points = calculator
                .invariants(points.iter().map(|p| p.0).collect(), points.iter().map(|p| p.1).collect())
                .unwrap();
            let evaluation = calculator
                .evaluate_subprocess_detailed(
                    subprocess,
                    &[NamedTerm::parse("2Re((ytqcd+ytmt+ytmb) top*)").unwrap(), NamedTerm::parse("2Re(qcd2l qcd1l*)").unwrap()],
                    &points,
                    AlphaS::Reference,
                    RenormalisationScale::Reference,
                    HelicitySelection::Summed,
                )
                .unwrap();
            for (q, values) in evaluation.values.iter().enumerate() {
                for (i, value) in values.iter().enumerate() {
                    assert!(value.is_finite() && *value != 0.0, "{subprocess} quantity {q} point {i}: {value}");
                    // the top pieces meet the default target with the banks' error claims; the
                    // bottom pieces' estimates are dominated by the two-loop bottom bank's
                    // conservative claims (module documentation of the provider)
                    assert!(
                        q == 1 || evaluation.term_met[q][i],
                        "{subprocess} quantity {q} point {i}: {}",
                        evaluation.relative_errors[q][i]
                    );
                    assert!(evaluation.relative_errors[q][i] < 1e-2, "{subprocess} quantity {q}: {}", evaluation.relative_errors[q][i]);
                }
            }
        }
        let statistics = provider.engine().statistics();
        assert_eq!(statistics.transports, 0);
        // 2 points x (1L, 2L) x (top, bottom), each once
        assert_eq!(statistics.nodes, 8, "{statistics:?}");
        let reports = provider.reports();
        assert!(reports.iter().all(|r| r.vectors.iter().all(|v| !v.origin.is_transported())));
        // the ladder converged everywhere; what misses the provider's target is the masters'
        for report in &reports {
            assert!(report.relative_error <= 2.0 * report.master_relative_error + 1e-11, "{report:?}");
        }
    });
}

#[test]
fn top_pieces_never_touch_the_bottom_banks() {
    symbolic(|| {
        let provider = Arc::new(provider_with(RegionPolicy::NodesOnly));
        let calculator = Calculator::builder().qcd_two_loop(provider.clone()).build().unwrap();
        let values = squared(&calculator, Subprocess::QgHq, "2Re((ytqcd+ytmt) top*)", &[node(1002, 7)]).unwrap();
        assert!(values[0].is_finite());
        let reports = provider.reports();
        assert_eq!(reports.len(), 2, "ytqcd and ytmt");
        for report in &reports {
            assert!(report.vectors.iter().all(|v| v.mass == "top"), "{report:?}");
        }
        assert_eq!(provider.engine().statistics().nodes, 2);
        // the same request again: every vector and result from the caches
        let again = squared(&calculator, Subprocess::QgHq, "2Re((ytqcd+ytmt) top*)", &[node(1002, 7)]).unwrap();
        assert_eq!(values, again);
        assert_eq!(provider.engine().statistics().nodes, 2);
        assert_eq!(provider.reports().len(), 2, "no new evaluation");
        // the crossed orientation at the same point reuses the vectors (t <-> u relabelled)
        let crossed = squared(&calculator, Subprocess::GqHq, "2Re((ytqcd+ytmt) top*)", &[node(1002, 7)]).unwrap();
        assert!(crossed[0].is_finite());
        assert_eq!(provider.engine().statistics().nodes, 2);
    });
}

#[test]
fn bose_symmetry_crossing_and_charge_conjugation_at_nodes() {
    symbolic(|| {
        let bose = Arc::new(provider_with(RegionPolicy::NodesOnly));
        let plain = Arc::new(GridProvider::new(GridProviderOptions {
            engine: subset_engine(RegionPolicy::NodesOnly),
            bose_orientation: false,
            ..GridProviderOptions::default()
        }));
        // (2001, m = 4) and (2001, m = 17) are mirror images: t <-> u
        let (p, q) = (node(2001, 4), node(2001, 17));
        let inputs = grid_inputs();
        for contribution in [Contribution::TopTwoLoopQcd, Contribution::TopTwoLoopTopBubble, Contribution::BottomTwoLoopQcd] {
            // g g > H g at the backward point: evaluated at (s, t) directly or at (s, u)
            // with Bose symmetry; the form factors agree within their estimates
            let a = bose.two_loop(contribution, Subprocess::GgHg, &batch(&[q]), &inputs).unwrap().remove(0).unwrap();
            let b = plain.two_loop(contribution, Subprocess::GgHg, &batch(&[q]), &inputs).unwrap().remove(0).unwrap();
            let mut worst = 0.0f64;
            for i in 0..4 {
                let scale = a.coefficients.iter().flatten().map(|row| row[i].re.hypot(row[i].im)).fold(0.0, f64::max);
                for (k, (ra, rb)) in a.coefficients.iter().zip(&b.coefficients).enumerate() {
                    for n in 0..3 {
                        let d = (ra[n][i].re - rb[n][i].re).hypot(ra[n][i].im - rb[n][i].im);
                        let allowed = a.errors[k][n][i] + b.errors[k][n][i];
                        worst = worst.max(d / scale);
                        assert!(d <= allowed.max(1e-13 * scale), "{contribution:?} eps^{} L^{n} F{}: {d:e} > {allowed:e}", k as i32 - 2, i + 1);
                    }
                }
            }
            println!("{contribution:?}: Bose orientation vs plain at z = 0.81, worst difference on the form factors' scales {worst:.2e}");
        }
        let calculator = Calculator::builder().qcd_two_loop(bose).build().unwrap();
        for term in ["2Re(qcd2l qcd1l*)", "|ytqcd + ybqcd|^2"] {
            let value = |subprocess, point| squared(&calculator, subprocess, term, &[point]).unwrap()[0];
            let close = |a: f64, b: f64, what: &str| {
                assert!((a - b).abs() <= 1e-9 * a.abs().max(b.abs()), "{term} {what}: {a:e} vs {b:e}");
            };
            // Bose symmetry of g g > H g: |M|^2(s, t, u) = |M|^2(s, u, t)
            close(value(Subprocess::GgHg, p), value(Subprocess::GgHg, q), "g g > H g at mirror points");
            // the quark in the other beam is the mirror point
            close(value(Subprocess::QQbarHg, p), value(Subprocess::QbarQHg, q), "q q~ / q~ q");
            close(value(Subprocess::QgHq, p), value(Subprocess::GqHq, q), "q g / g q");
            // charge conjugation: q~ g > H q~ = q g > H q
            close(value(Subprocess::QgHq, p), value(Subprocess::QbargHqbar, p), "charge conjugation q g");
            close(value(Subprocess::GqHq, p), value(Subprocess::GqbarHqbar, p), "charge conjugation g q");
        }
    });
}

#[test]
fn points_are_refused_where_they_must_be() {
    symbolic(|| {
        let nodes_only = calculator(RegionPolicy::NodesOnly);
        // t = u exactly (exact in binary64 too): every two-loop piece, Error::Accuracy
        let s = 1.0e6;
        let half = (MH2 - s) / 2.0;
        let error = squared(&nodes_only, Subprocess::GgHg, "2Re(ytqcd top*)", &[(s, half)]).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Accuracy, "{error}");
        assert!(error.to_string().contains("t = u"), "{error}");
        let error = squared(&nodes_only, Subprocess::QgHq, "2Re(ytmb top*)", &[(s, half)]).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Accuracy, "{error}");
        // one loop at t = u is fine
        assert!(squared(&nodes_only, Subprocess::GgHg, "|top|^2", &[(s, half)]).unwrap()[0] > 0.0);
        // nodes only: an off-node point fails at once, naming the policy
        let error = squared(&nodes_only, Subprocess::QgHq, "2Re(ytqcd top*)", &[(1.0e6, -3.0e5)]).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Unsupported, "{error}");
        assert!(error.to_string().contains("not a stored node"), "{error}");
        // the grid's range: below sqrt(s) = 129 GeV
        let grid = calculator(RegionPolicy::GridRange);
        let error = squared(&grid, Subprocess::GgHg, "2Re(ytqcd top*)", &[(128.0 * 128.0, -500.0)]).unwrap_err();
        assert!(error.to_string().contains("outside the QCD grid's range"), "{error}");
        // a massless bottom: the bottom pieces are refused, the top pieces are not affected
        let massless = Calculator::builder()
            .mb("0")
            .unwrap()
            .qcd_two_loop(Arc::new(provider_with(RegionPolicy::NodesOnly)))
            .build()
            .unwrap();
        assert!(squared(&massless, Subprocess::GgHg, "2Re(ybqcd bottom*)", &[node(999, 6)]).is_err());
        assert!(squared(&massless, Subprocess::GgHg, "2Re(ytqcd top*)", &[node(999, 6)]).unwrap()[0].is_finite());
    });
}

#[test]
fn the_engine_refuses_singular_targets_and_names_the_loci_of_empty_cells() {
    symbolic(|| {
        let engine = MasterEngine::new(subset_engine(RegionPolicy::Anywhere), Arc::new(pp_hj::masters::engine::GeneralRouteTransport::new()));
        let pp4 = Mass::Top.pp4();
        // on the threshold s = 4 mt^2
        let threshold = VectorRequest {
            system: System::TwoLoop,
            mass: Mass::Top,
            point: [pp4.clone(), Rational::from(4), Rational::from((-1, 1))],
        };
        let error = engine.vector(&threshold).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Kinematics, "{error}");
        assert!(error.to_string().contains("s - 4"), "{error}");
        // unphysical
        let unphysical = VectorRequest {
            point: [pp4.clone(), Rational::from(10), Rational::from(1)],
            ..threshold.clone()
        };
        assert_eq!(engine.vector(&unphysical).unwrap_err().kind(), ErrorKind::Kinematics);
        // below sqrt(s) = 127.6 GeV at z = 0.9 the two-loop top cell has no record: the error
        // names the loci in between
        let m2 = Mass::Top.mass_squared();
        let s = &Rational::from(127 * 127) / &m2;
        let t = -(&Rational::from((9, 10)) * &(&s - &pp4));
        let empty = VectorRequest {
            point: [pp4, s, t],
            ..threshold
        };
        let error = engine.plan(&empty).unwrap_err();
        assert!(error.to_string().contains("complex kinematics"), "{error}");
    });
}

#[test]
fn plans_reach_any_mass_ratio() {
    symbolic(|| {
        let engine = MasterEngine::new(subset_engine(RegionPolicy::Anywhere), Arc::new(pp_hj::masters::engine::GeneralRouteTransport::new()));
        // the validation point at the printed numbers' top mass 173.0547 (off the grid)
        let mt = pp_hj::params::decimal("173.0547").unwrap();
        let mt2 = &mt * &mt;
        let mh2 = Rational::from(15625);
        let s = Rational::from(1_000_000);
        let t = pp_hj::params::decimal("-295752.5845992912").unwrap();
        let target = [&mh2 / &mt2, &s / &mt2, &t / &mt2];
        let request = VectorRequest {
            system: System::TwoLoop,
            mass: Mass::Top,
            point: target.clone(),
        };
        let plan = engine.plan(&request).unwrap();
        assert!(!plan.node);
        assert_eq!(plan.mass, Mass::Top);
        assert_eq!(plan.start[0], Mass::Top.pp4().to_string(), "from the grid's mass ratio");
        assert_eq!(plan.path.len(), 1, "one straight segment in (pp4, s, t): {plan:?}");
        assert_eq!(plan.path[0][0], target[0].to_string());
        // the grid's mass: the nearest record of the cell, one segment
        let grid = Mass::Top.mass_squared();
        let request = VectorRequest {
            point: [&mh2 / &grid, &s / &grid, &t / &grid],
            ..request
        };
        let plan = engine.plan(&request).unwrap();
        assert_eq!(plan.path.len(), 1);
        assert!(plan.distance < 0.1, "{plan:?}");
        // a bottom mass of 4.7 GeV (another card): from the bottom bank
        let mb = pp_hj::params::decimal("4.7").unwrap();
        let mb2 = &mb * &mb;
        let request = VectorRequest {
            system: System::OneLoop,
            mass: Mass::Bottom,
            point: [&mh2 / &mb2, &s / &mb2, &t / &mb2],
        };
        let plan = engine.plan(&request).unwrap();
        assert_eq!(plan.mass, Mass::Bottom);
        assert_eq!(plan.start[0], Mass::Bottom.pp4().to_string());
    });
}

/// A bank of the shipped subset of `system` and `mass` reduced to the given grid nodes,
/// written to a fresh directory.
fn reduced_bank(system: System, mass: Mass, nodes: &[(u32, u32)], tag: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!("pp_hj_qcd_provider_{tag}_{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let source = shipped().join(format!("{}-{}.pphj", system.name(), mass.name()));
    let bank = BankFile::open(&source).unwrap();
    let points: Vec<[Rational; 3]> = nodes.iter().map(|&(e, m)| grid_point(mass, e, m)).collect();
    let output = directory.join(format!("{}-{}.pphj", system.name(), mass.name()));
    assert_eq!(write_subset(&bank, &points, &output).unwrap(), nodes.len());
    output
}

#[test]
fn one_loop_transports_reproduce_stored_neighbours_within_their_estimates() {
    symbolic(|| {
        for mass in Mass::ALL {
            // the engine sees only the record at (999, 6) and must transport to (1002, 6)
            // and, in the angle, to (999, 7)
            let file = reduced_bank(System::OneLoop, mass, &[(999, 6)], mass.name());
            let engine = MasterEngine::new(
                EngineOptions {
                    directories: Vec::new(),
                    files: vec![file.clone()],
                    ..EngineOptions::default()
                },
                Arc::new(pp_hj::masters::engine::GeneralRouteTransport::new()),
            );
            let full = MasterEngine::new(subset_engine(RegionPolicy::NodesOnly), Arc::new(pp_hj::masters::engine::GeneralRouteTransport::new()));
            for (e, m) in [(1002, 6), (999, 7)] {
                let point = grid_point(mass, e, m);
                let request = VectorRequest {
                    system: System::OneLoop,
                    mass,
                    point: point.clone(),
                };
                let transported = engine.vector(&request).unwrap();
                assert!(transported.origin.is_transported(), "{:?}", transported.origin);
                let stored = full.node_vector(System::OneLoop, mass, &point).unwrap();
                let mut worst_ratio = 0.0f64;
                let mut digits = f64::INFINITY;
                for (i, (a, b)) in transported.vector.values.iter().zip(&stored.values).enumerate() {
                    for k in 0..6 {
                        // the difference in MPFR, then its size
                        let re = a[k].re.clone() - &b[k].re;
                        let im = a[k].im.clone() - &b[k].im;
                        let d = re.to_f64().hypot(im.to_f64());
                        let estimate = transported.vector.errors[i][k] + stored.errors[i][k];
                        if d > 0.0 {
                            worst_ratio = worst_ratio.max(d / estimate);
                            let scale = b[k].re.to_f64().hypot(b[k].im.to_f64()).max(1.0);
                            digits = digits.min(-(d / scale).log10());
                        }
                        assert!(d <= estimate, "{} {e} {m} master {i} eps^{k}: {d:e} > {estimate:e}", mass.name());
                    }
                }
                println!(
                    "1L {} (999, 6) -> ({e}, {m}): {digits:.1} digits, worst difference / estimate {worst_ratio:.2e}, {:.2} s",
                    mass.name(),
                    transported.seconds.total()
                );
                assert!(digits > 25.0, "{digits}");
            }
            std::fs::remove_dir_all(file.parent().unwrap()).ok();
        }
    });
}

fn number(value: &Value) -> f64 {
    match value {
        Value::String(text) => text.replace("*^", "e").parse().unwrap(),
        other => other.as_f64().unwrap(),
    }
}

fn exact(text: &str) -> f64 {
    match text.split_once('/') {
        Some((a, b)) => a.parse::<f64>().unwrap() / b.parse::<f64>().unwrap(),
        None => text.parse().unwrap(),
    }
}

#[test]
fn one_loop_gg_to_eps2_from_transported_masters_matches_the_old_worker() {
    symbolic(|| {
        let text = include_str!("qcd_data/validation_point_one_loop.json");
        let data: Value = serde_json::from_str(text).unwrap();
        let provider = shared();
        let mut worst = 0.0f64;
        let mut compared = 0;
        for configuration in data["configurations"].as_array().unwrap() {
            let name = configuration["name"].as_str().unwrap();
            let grid = name.starts_with("grid_exact");
            let mt = if grid { (359375.0f64 / 12.0).sqrt() } else { 173.0547 };
            let inputs = TwoLoopInputs {
                mt,
                top_on_grid: grid,
                ..grid_inputs()
            };
            for entry in configuration["entries"].as_array().unwrap() {
                let subprocess = Subprocess::parse(entry["process"].as_str().unwrap()).unwrap();
                if subprocess != Subprocess::GgHg {
                    continue;
                }
                let order = entry["eps_order"].as_i64().unwrap() as i8;
                let (contribution, y) = match entry["piece"].as_str().unwrap() {
                    "yt" => (Contribution::TopLoop, number(&configuration["yt"])),
                    _ => (Contribution::BottomLoop, number(&configuration["yb"])),
                };
                let s = exact(entry["s"].as_str().unwrap());
                let t = exact(entry["t"].as_str().unwrap());
                let u = MH2 - s - t;
                let mu = exact(entry["mu"].as_str().unwrap());
                let laurent = provider
                    .one_loop(contribution, subprocess, &batch(&[(s, t)]), &inputs)
                    .unwrap()
                    .remove(0)
                    .unwrap();
                let (values, _) = laurent.at(order, (mu * mu / MH2).ln()).unwrap();
                let plugin = one_loop::to_plugin(subprocess, &values, s, t, u, y);
                let expected: Vec<Complex<f64>> = entry["ff"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|pair| Complex::new(pair[0].as_f64().unwrap(), pair[1].as_f64().unwrap()))
                    .collect();
                let scale = expected.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
                for (i, want) in expected.iter().enumerate() {
                    let error = (plugin[i].re - want.re).hypot(plugin[i].im - want.im) / scale;
                    worst = worst.max(error);
                    compared += 1;
                    assert!(error < 1e-10, "{name} {entry}: FF{} {:?} vs {want:?} ({error:.2e})", i + 1, plugin[i]);
                }
            }
        }
        assert!(compared >= 2 * 2 * 3 * 3 * 4, "{compared}");
        println!("{compared} g g > H g one-loop form factors (eps^0..2) at the validation point, worst {worst:.2e}");
        // every vector came from a transport (the validation point is not a node)
        let reports = provider.reports();
        assert!(reports.iter().any(|r| r.vectors.iter().any(|v| v.origin.is_transported())));
    });
}

#[test]
fn the_default_calculator_uses_the_grid_provider() {
    symbolic(|| {
        let calculator = Calculator::builder().qcd_bank(shipped()).qcd_region(RegionPolicy::NodesOnly).build().unwrap();
        let grid = calculator.qcd_grid().expect("the default two-loop source");
        assert_eq!(grid.region(), RegionPolicy::NodesOnly);
        assert!(grid.engine().options().directories[0].ends_with("data/cache/qcd"));
        let values = squared(&calculator, Subprocess::QQbarHg, "2Re(ytmb top*)", &[node(345, 6)]).unwrap();
        assert!(values[0].is_finite());
        // an explicit source replaces it
        let other = Calculator::builder()
            .qcd_two_loop(Arc::new(pp_hj::qcd::provider::TwoLoopUnavailable))
            .build()
            .unwrap();
        assert!(other.qcd_grid().is_none());
        assert!(matches!(
            squared(&other, Subprocess::QQbarHg, "2Re(ytmb top*)", &[node(345, 6)]),
            Err(Error::Unsupported(_))
        ));
        assert!(Calculator::builder().qcd_bank("/nonexistent/qcd").build().is_err());
        let options = QcdOptions::default();
        assert_eq!(options.nf, 5);
    });
}
