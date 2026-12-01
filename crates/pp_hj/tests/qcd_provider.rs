//! The two-loop QCD provider ([`pp_hj::qcd::grid_provider::GridProvider`]) and its master
//! engine ([`pp_hj::masters::engine`]), on the shipped subset of the QCD banks
//! (`data/cache/qcd`):
//!
//! * the two-loop pieces at bank nodes, for every subprocess, without a transport;
//! * pruning (top pieces never touch the bottom banks), the caches, the Bose-symmetric
//!   orientation of `g g > H g`, crossing and charge conjugation of the squares;
//! * refusals: `t = u`, the region policies, the singular loci, cells without records
//!   (also the two slivers inside the grid's range next to the top threshold);
//! * the transport budget (Taylor charts and the wall-clock cap: [`Error::Budget`] per
//!   point, naming the plan), missing banks ([`Error::MissingBank`]), the calculator's
//!   threads and budget;
//! * plans for any mass ratio (the validation card's top mass is off the grid);
//! * one- and two-loop transports through the engine against stored neighbours, within
//!   their error estimates, with the kernel (the default transport) and the general route;
//! * the one-loop `g g > H g` to `eps^2` from transported one-loop masters at the
//!   validation point, against the old worker (`validation_point_one_loop.json`);
//! * the plugin's printed validation numbers at the validation card's top mass (off the
//!   grid) and a near-node point (C5) against the old worker, with the kernel;
//! * the collinear edge: the kernel serves it within its default budget.
//!
//! Two-loop transports take seconds with the kernel and minutes on RustFlow's general
//! route; the general-route tests of two-loop transports are ignored and run with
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
use pp_hj::masters::engine::{
    EngineOptions, GENERAL_ROUTE_TRANSPORT_CHARTS, GeneralRouteTransport, MasterEngine, MasterTransport, ONE_LOOP_CHART_FACTOR,
    QcdTransport, RegionPolicy, TransportBudget, VectorOrigin, VectorRequest,
};
use pp_hj::masters::kernel::KernelTransport;
use pp_hj::masters::release::{grid_point, write_subset};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::one_loop;
use pp_hj::qcd::provider::{QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{QcdOptions, QcdOutput, RenormalisationScale, Scheme, Subprocess};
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
                    // both terms meet the default target with the banks' error claims (the
                    // two-loop bottom bank's are conservative: they dominate the estimates of
                    // the bottom pieces, about 1e-10..1e-8 of the term at these nodes)
                    assert!(
                        evaluation.term_met[q][i],
                        "{subprocess} quantity {q} point {i}: {}",
                        evaluation.relative_errors[q][i]
                    );
                    assert!(evaluation.relative_errors[q][i] < 1e-7, "{subprocess} quantity {q}: {}", evaluation.relative_errors[q][i]);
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
fn the_engine_refuses_singular_targets_and_plans_empty_cells_through_complex_kinematics() {
    symbolic(|| {
        let engine = MasterEngine::new(subset_engine(RegionPolicy::Anywhere), Arc::new(KernelTransport::default()));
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
        // at z = 0.9 below sqrt(s) = 127.4 GeV (t > -545 GeV^2) the two-loop top cell has no record:
        // the plan passes the locus in between, (t - mH^2)^2 + 16 MT^2 t = 0 (the branch locus of
        // r17), through complex kinematics on the side of its +i0 prescription (m^2 - i0) from the
        // corner record at 129 GeV
        let m2 = Mass::Top.mass_squared();
        let s = &Rational::from(127 * 127) / &m2;
        let t = -(&Rational::from((9, 10)) * &(&s - &pp4));
        let empty = VectorRequest {
            point: [pp4, s, t],
            ..threshold
        };
        let plan = engine.plan(&empty).unwrap();
        assert_eq!(plan.imaginary.len(), plan.path.len());
        assert_eq!(plan.bridges.len(), 1);
        assert_eq!(plan.bridges[0].text, "pp4^2 - 2*pp4*t + t^2 + 16*t");
        assert_eq!((plan.bridges[0].side, plan.bridges[0].radicand_of.clone()), (1, vec!["r17".to_string()]));
        // inside the grid's range: the two slivers just above the top threshold at the edge
        // angles (sqrt(s) = 346.11..346.90 GeV, z < 0.00524 or z > 0.99476) have no record
        // of the two-loop top system (no grid node lies in their cells: checked here for
        // every integer sqrt(s) from 300 to 400 GeV and every angle). With the shipped subset
        // both are reached through complex kinematics from the corner record at 132 GeV,
        // z = 0.995 (two loci: pp4^2 - pp4*t + t = 0, then the threshold s + i0), the one at
        // z < 0.00524 at its crossed target (t <-> u); the one-loop systems are served there
        let pp4 = Mass::Top.pp4();
        let set = pp_hj::masters::singular::SingularSet::of(System::TwoLoop).unwrap();
        let s = &Rational::from((3465 * 3465, 100)) / &m2;
        let half = Rational::from((1, 2));
        for z in [Rational::from((51, 10000)), Rational::from((9949, 10000))] {
            let t = -(&z * &(&s - &pp4));
            let point = [pp4.clone(), s.clone(), t];
            assert!(pp_hj::masters::engine::in_grid_range(&point));
            let cell = set.signs(&point);
            for e in 300..=400 {
                for m in 0..=20 {
                    assert_ne!(set.signs(&grid_point(Mass::Top, e, m)), cell, "({e}, {m}) in the sliver's cell");
                }
            }
            let sliver = VectorRequest {
                system: System::TwoLoop,
                mass: Mass::Top,
                point: point.clone(),
            };
            let plan = engine.plan(&sliver).unwrap();
            let loci: Vec<&str> = plan.bridges.iter().map(|b| b.text.as_str()).collect();
            assert_eq!(loci, ["pp4^2 - pp4*t + t", "s - 4"]);
            assert!(plan.bridges.iter().all(|b| b.side == 1));
            assert_eq!(plan.crossed, z < half);
            let one_loop = VectorRequest {
                system: System::OneLoop,
                ..sliver
            };
            assert!(engine.plan(&one_loop).is_ok(), "{z}");
        }
    });
}

#[test]
fn plans_reach_any_mass_ratio() {
    symbolic(|| {
        let engine = MasterEngine::new(subset_engine(RegionPolicy::Anywhere), Arc::new(KernelTransport::default()));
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

/// The two transports with the digits that their transports between neighbouring records
/// reach at least: the kernel its target (16 digits by default), the general route its 30
/// digits with margin.
fn transports() -> [(QcdTransport, Arc<dyn MasterTransport>, f64); 2] {
    [
        (QcdTransport::Kernel, Arc::new(KernelTransport::default()), 16.0),
        (QcdTransport::GeneralRoute, Arc::new(GeneralRouteTransport::new()), 25.0),
    ]
}

#[test]
fn one_loop_transports_reproduce_stored_neighbours_within_their_estimates() {
    symbolic(|| {
        for (kind, transport, min_digits) in transports() {
            for mass in Mass::ALL {
                // the engine sees only the record at (999, 6) and must transport to (1002, 6),
                // in the angle to (999, 7), and to (1002, 15), the mirror image of (1002, 6):
                // no record shares its cell (t <-> u lies between), so the crossed target is
                // transported, and the vector is that of (1002, 6)
                let file = reduced_bank(System::OneLoop, mass, &[(999, 6)], &format!("{}_{}", kind.name(), mass.name()));
                let engine = MasterEngine::new(
                    EngineOptions {
                        directories: Vec::new(),
                        files: vec![file.clone()],
                        budget: kind.default_budget(),
                        ..EngineOptions::default()
                    },
                    transport.clone(),
                );
                let full = MasterEngine::new(subset_engine(RegionPolicy::NodesOnly), transport.clone());
                for (e, m, crossed) in [(1002, 6, false), (999, 7, false), (1002, 15, true)] {
                    let point = grid_point(mass, e, m);
                    let request = VectorRequest {
                        system: System::OneLoop,
                        mass,
                        point: point.clone(),
                    };
                    let plan = engine.plan(&request).unwrap();
                    assert_eq!((plan.crossed, plan.path.len()), (crossed, 1), "{plan:?}");
                    let transported = engine.vector(&request).unwrap();
                    assert!(transported.origin.is_transported(), "{:?}", transported.origin);
                    assert_eq!(transported.crossed, crossed);
                    let at = if crossed { grid_point(mass, e, 21 - m) } else { point.clone() };
                    let stored = full.node_vector(System::OneLoop, mass, &at).unwrap();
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
                        "1L {} {} (999, 6) -> ({e}, {m}){}: {digits:.1} digits, worst difference / estimate {worst_ratio:.2e}, {:.3} s",
                        kind.name(),
                        mass.name(),
                        if crossed { " crossed" } else { "" },
                        transported.seconds.total()
                    );
                    assert!(digits > min_digits, "{digits}");
                }
                std::fs::remove_dir_all(file.parent().unwrap()).ok();
            }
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
        // the generic g g > H g entry points send two-loop terms to the QCD evaluator
        let (s, t) = node(345, 6);
        let points = calculator.invariants(vec![s], vec![t]).unwrap();
        let term = NamedTerm::parse("2Re((ytqcd+ytmt) top*)").unwrap();
        let generic = calculator.evaluate(std::slice::from_ref(&term), &points, AlphaS::Reference, HelicitySelection::Summed).unwrap();
        let detailed = calculator.evaluate_detailed(std::slice::from_ref(&term), &points, AlphaS::Reference, HelicitySelection::Summed).unwrap();
        let direct = squared(&calculator, Subprocess::GgHg, "2Re((ytqcd+ytmt) top*)", &[(s, t)]).unwrap();
        assert_eq!(generic[0][0], direct[0]);
        assert_eq!(detailed.values[0][0], direct[0]);
        assert!(detailed.met[0]);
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

// -------------------------------------------------------------------------------------
// Two-loop transports (seconds with the kernel; the general route's are ignored: minutes
// each)
// -------------------------------------------------------------------------------------

/// The ignored tests run their transports in parallel with a licence.
fn threads() -> Option<usize> {
    Some(4)
}

/// A two-loop transport from the record at (999, 6) to its neighbour (1002, 6), against the
/// stored neighbour, within the error estimates of both; at least `min_digits(mass)` digits
/// (the two-loop bottom bank's values are good to about 21 digits, rounded 24 bits below
/// its claim).
fn two_loop_neighbour(kind: QcdTransport, transport: Arc<dyn MasterTransport>, min_digits: fn(Mass) -> f64) {
    for mass in Mass::ALL {
        let file = reduced_bank(System::TwoLoop, mass, &[(999, 6)], &format!("two_loop_{}_{}", kind.name(), mass.name()));
        let engine = MasterEngine::new(
            EngineOptions {
                directories: Vec::new(),
                files: vec![file.clone()],
                budget: kind.default_budget(),
                ..EngineOptions::default()
            },
            transport.clone(),
        );
        let full = MasterEngine::new(subset_engine(RegionPolicy::NodesOnly), transport.clone());
        let point = grid_point(mass, 1002, 6);
        let request = VectorRequest {
            system: System::TwoLoop,
            mass,
            point: point.clone(),
        };
        let transported = engine.vector(&request).unwrap();
        assert!(transported.origin.is_transported());
        let stored = full.node_vector(System::TwoLoop, mass, &point).unwrap();
        let mut digits = f64::INFINITY;
        let mut worst_ratio = 0.0f64;
        for (i, (a, b)) in transported.vector.values.iter().zip(&stored.values).enumerate() {
            for k in 0..6 {
                let re = a[k].re.clone() - &b[k].re;
                let im = a[k].im.clone() - &b[k].im;
                let d = re.to_f64().hypot(im.to_f64());
                let estimate = transported.vector.errors[i][k] + stored.errors[i][k];
                assert!(d <= estimate, "master {i} eps^{k}: {d:e} > {estimate:e}");
                if d > 0.0 {
                    worst_ratio = worst_ratio.max(d / estimate);
                    digits = digits.min(-(d / b[k].re.to_f64().hypot(b[k].im.to_f64()).max(1.0)).log10());
                }
            }
        }
        println!(
            "2L {} {} (999, 6) -> (1002, 6): {digits:.1} digits, worst difference / estimate {worst_ratio:.2e}, {:.2} s ({:?})",
            kind.name(),
            mass.name(),
            transported.seconds.total(),
            transported.origin
        );
        assert!(digits > min_digits(mass), "{} {digits}", mass.name());
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
    }
}

#[test]
fn two_loop_kernel_transports_reproduce_a_stored_neighbour_within_their_estimates() {
    symbolic(|| two_loop_neighbour(QcdTransport::Kernel, Arc::new(KernelTransport::default()), |_| 16.0));
}

#[test]
#[ignore = "two-loop transports at both masses: about 10-15 minutes on RustFlow's general route"]
fn two_loop_general_route_transports_reproduce_a_stored_neighbour_within_their_estimates() {
    symbolic(|| {
        two_loop_neighbour(QcdTransport::GeneralRoute, Arc::new(GeneralRouteTransport::new()), |mass| match mass {
            Mass::Top => 25.0,
            Mass::Bottom => 20.0,
        })
    });
}

#[test]
fn the_printed_validation_numbers_with_transported_masters() {
    symbolic(|| {
        // pphj_validation_results.txt: MH = MU_R = 125, MT = ymt = 173.0547 (the printed
        // numbers' top mass, off the grid), MB = ymb = 4.2, nf = 5, aS = 0.118
        let inputs = pp_hj::params::SmInputs::from_decimals(["132.2319", "1.16639e-5", "91.1876", "125", "173.0547", "173.0547", "0.118"])
            .unwrap()
            .with_bottom("4.2", "4.2")
            .unwrap();
        let provider = Arc::new(GridProvider::new(GridProviderOptions {
            engine: subset_engine(RegionPolicy::Anywhere),
            threads: threads(),
            ..GridProviderOptions::default()
        }));
        let calculator = Calculator::builder()
            .inputs(inputs)
            .qcd_two_loop(provider.clone())
            .precision_target(1e-9)
            .build()
            .unwrap();
        const MOMENTA: [f64; 16] = [
            0.50000000000000000E+03, 0.0, 0.0, 0.50000000000000000E+03,
            0.50000000000000000E+03, 0.0, 0.0, -0.50000000000000000E+03,
            0.50781249999999989E+03, 0.10919109249939791E+03, 0.43788030840236956E+03, -0.19643491540070883E+03,
            0.49218750000000011E+03, -0.10919109249939793E+03, -0.43788030840236962E+03, 0.19643491540070877E+03,
        ];
        let points = calculator.momenta(&MOMENTA).unwrap();
        let rows = [
            (Subprocess::GgHg, 1.1760899905579926E-003, -6.5051125360046573E-005),
            (Subprocess::QQbarHg, 7.6556204223734661E-005, -3.8986824946822173E-005),
            (Subprocess::QgHq, 2.9512722165391040E-004, 6.9332482079887978E-005),
            (Subprocess::GqHq, 4.8478304668049021E-005, 1.6113997560826668E-005),
        ];
        for (subprocess, one, two) in rows {
            let evaluate = |term: &str| {
                calculator
                    .evaluate_subprocess(
                        subprocess,
                        &[NamedTerm::parse(term).unwrap()],
                        &points,
                        AlphaS::Reference,
                        RenormalisationScale::Reference,
                        HelicitySelection::Summed,
                    )
                    .unwrap()[0][0]
            };
            let x = evaluate("|top|^2");
            let y = evaluate("2Re((ytqcd+ytmt) top*)");
            println!("{subprocess}: one loop {:+.2e}, two loops {:+.2e}", x / one - 1.0, y / two - 1.0);
            assert!((x / one - 1.0).abs() < 1e-12, "{subprocess}: {x:e} vs {one:e}");
            assert!((y / two - 1.0).abs() < 1e-9, "{subprocess}: {y:e} vs {two:e}");
        }
        for report in provider.reports() {
            println!("{} {}: {:?}", report.subprocess, report.piece, report.vectors.iter().map(|v| (&v.system, &v.mass, v.seconds.total())).collect::<Vec<_>>());
        }
    });
}

#[test]
fn a_near_node_point_matches_the_old_worker() {
    symbolic(|| {
        let data: Value = {
            use std::io::Read;
            let bytes = std::fs::read(format!("{}/tests/qcd_data/provider_oracle_C5.json.gz", env!("CARGO_MANIFEST_DIR"))).unwrap();
            let mut text = String::new();
            flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut text).unwrap();
            serde_json::from_str(&text).unwrap()
        };
        // the node next to C5 only: every vector is transported from (801 GeV, m = 19)
        let provider = GridProvider::new(GridProviderOptions {
            engine: EngineOptions {
                directories: vec![PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/qcd_data/provider_nodes")],
                ..EngineOptions::default()
            },
            threads: threads(),
            ..GridProviderOptions::default()
        });
        let inputs = grid_inputs();
        let lines = data["lines"].as_array().unwrap();
        let point = &lines[0]["point"];
        let (s, t, u) = (exact(point["s"].as_str().unwrap()), exact(point["t"].as_str().unwrap()), exact(point["u"].as_str().unwrap()));
        let all = [
            Contribution::TopLoop,
            Contribution::BottomLoop,
            Contribution::TopTwoLoopQcd,
            Contribution::TopTwoLoopTopBubble,
            Contribution::TopTwoLoopBottomBubble,
            Contribution::BottomTwoLoopQcd,
            Contribution::BottomTwoLoopBottomBubble,
            Contribution::BottomTwoLoopTopBubble,
        ];
        provider.prepare(&all, Subprocess::GgHg, &batch(&[(s, t)]), &inputs).unwrap();
        let he = |piece: &str| -> Option<f64> {
            match piece {
                "ytmb" => Some(4.0 / 3.0 * (359375.0f64 / 12.0).ln() / (16.0 * std::f64::consts::PI.powi(2))),
                "ybmt" => Some(4.0 / 3.0 * (4.2f64 * 4.2).ln() / (16.0 * std::f64::consts::PI.powi(2))),
                _ => None,
            }
        };
        let mut worst = 0.0f64;
        let mut compared = 0;
        for line in lines {
            let name = line["process"].as_str().unwrap();
            let (subprocess, point) = if name.contains("[t<->u]") {
                (Subprocess::GgHg, (s, u))
            } else {
                (Subprocess::parse(name).unwrap(), (s, t))
            };
            let k = batch(&[point]).get(0);
            let yt = number(&line["inputs_sent"]["yt"]);
            let yb = number(&line["inputs_sent"]["yb"]);
            let form_factors = &line["form_factors"];
            for (loop_key, pieces) in form_factors.as_object().unwrap() {
                for (piece, orders) in pieces.as_object().unwrap() {
                    let c = match piece.as_str() {
                        "yt" => Contribution::TopLoop,
                        "yb" => Contribution::BottomLoop,
                        other => *Contribution::QCD_TWO_LOOP.iter().find(|c| c.plugin_switch() == Some(other)).unwrap(),
                    };
                    let y = if piece.starts_with("yb") { yb } else { yt };
                    let laurent = if loop_key == "one_loop" {
                        provider.one_loop(c, subprocess, &batch(&[point]), &inputs)
                    } else {
                        provider.two_loop(c, subprocess, &batch(&[point]), &inputs)
                    }
                    .unwrap()
                    .remove(0)
                    .unwrap();
                    let one_loop_partner = if piece == "ytmb" { Contribution::TopLoop } else { Contribution::BottomLoop };
                    let mut want_orders: Vec<(i8, Vec<Complex<f64>>)> = Vec::new();
                    for (order, values) in orders.as_object().unwrap() {
                        let order: i8 = order.parse().unwrap();
                        let corrected = line.get("corrected_two_loop_eps0").and_then(|c| c.get(piece.as_str())).filter(|_| order == 0);
                        let values = corrected.unwrap_or(values);
                        want_orders.push((order, values.as_array().unwrap().iter().map(|z| Complex::new(number(&z[0]), number(&z[1]))).collect()));
                    }
                    let n_ff = want_orders[0].1.len();
                    let piece_scale = want_orders.iter().flat_map(|(_, v)| v.iter()).map(|z| z.re.hypot(z.im)).fold(0.0, f64::max);
                    assert!(piece_scale > 0.0, "C5 {name} {piece}: no form factor");
                    for i in 0..n_ff {
                        // the form factor's scale over the orders; one that vanishes at every
                        // order (FF4 of ytmt) is compared on the scale of the piece
                        let own = want_orders.iter().map(|(_, v)| v[i].re.hypot(v[i].im)).fold(0.0, f64::max);
                        let scale = if own > 0.0 { own } else { piece_scale };
                        for (order, values) in &want_orders {
                            let (mine, _) = laurent.at(*order, 0.0).unwrap();
                            let plugin = one_loop::to_plugin(subprocess, &mine, k.s, k.t, k.u, y);
                            let mut want = values[i];
                            if let (Some(offset), true, 0) = (he(piece), subprocess.has_quarks(), *order) {
                                // the old code's He normalisation (data/qcd/README.md)
                                let f1 = provider.one_loop(one_loop_partner, subprocess, &batch(&[point]), &inputs).unwrap().remove(0).unwrap();
                                let (f1, _) = f1.at(0, 0.0).unwrap();
                                let f1 = one_loop::to_plugin(subprocess, &f1, k.s, k.t, k.u, y);
                                want = Complex::new(want.re + offset * f1[i].re, want.im + offset * f1[i].im);
                            }
                            let error = (plugin[i].re - want.re).hypot(plugin[i].im - want.im) / scale;
                            worst = worst.max(error);
                            compared += 1;
                            assert!(error < 1e-10, "C5 {name} {piece} eps^{order} FF{}: {:?} vs {want:?} ({error:.2e})", i + 1, plugin[i]);
                        }
                    }
                }
            }
        }
        println!("C5: {compared} form factors against the old worker, worst {worst:.2e} of the scale");
        assert!(compared > 500, "{compared}");
        for report in provider.reports().iter().filter(|r| r.subprocess == "g g > H g") {
            println!("{}: {:?}", report.piece, report.vectors.iter().map(|v| (&v.system, &v.mass, v.seconds.total())).collect::<Vec<_>>());
        }
    });
}

#[test]
fn points_outside_the_grid_are_transported_or_refused_by_policy() {
    symbolic(|| {
        let inputs = grid_inputs();
        // below the grid (sqrt(s) = 127 GeV) and above it (40 TeV), z = 0.3
        let outside = |sqrt_s: f64| {
            let s = sqrt_s * sqrt_s;
            (s, -0.3 * (s - MH2))
        };
        let points = [outside(127.0), outside(40_000.0)];
        let anywhere = provider_with(RegionPolicy::Anywhere);
        let results = anywhere.one_loop(Contribution::TopLoop, Subprocess::GgHg, &batch(&points), &inputs).unwrap();
        for (result, point) in results.iter().zip(&points) {
            let laurent = result.as_ref().unwrap_or_else(|e| panic!("{point:?}: {e}"));
            let (values, errors) = laurent.at(2, 0.0).unwrap();
            for i in 0..4 {
                let size = values[i].re.hypot(values[i].im);
                assert!(size.is_finite() && errors[i] <= 1e-10 * size.max(1e-300), "{point:?} F{}: {:?} +- {}", i + 1, values[i], errors[i]);
            }
        }
        let reports = anywhere.reports();
        assert!(reports.iter().all(|r| r.vectors.iter().all(|v| v.origin.is_transported())));
        for report in &reports {
            println!("one loop at sqrt(s) = {:.0} GeV: {:.2} s", report.point[0].sqrt(), report.vectors[0].seconds.total());
        }
        // the grid's range only: both refused at once
        let grid = provider_with(RegionPolicy::GridRange);
        for result in grid.one_loop(Contribution::TopLoop, Subprocess::GgHg, &batch(&points), &inputs).unwrap() {
            let error = result.unwrap_err();
            assert_eq!(error.kind(), ErrorKind::Unsupported);
            assert!(error.to_string().contains("outside the QCD grid's range"), "{error}");
        }
    });
}

#[test]
fn the_grid_is_installed_only_with_the_manifests_checksums() {
    use pp_hj::masters::fetch::{self, FetchOptions, FetchSource, GridManifest, GridAsset};
    let directory = std::env::temp_dir().join(format!("pp_hj_qcd_fetch_{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    // a manifest of one small asset: the shipped subset's one-loop top bank
    let source = shipped();
    let name = "qcd-1l-top.pphj";
    let sha256 = pp_hj::masters::release::sha256_file(&source.join(name)).unwrap();
    let bytes = std::fs::metadata(source.join(name)).unwrap().len();
    let records = BankFile::open(&source.join(name)).unwrap().len();
    let manifest = GridManifest {
        schema: "pp_hj-qcd-bank-manifest-v1".into(),
        release: "test".into(),
        assets: vec![GridAsset {
            name: name.into(),
            bytes,
            sha256: sha256.clone(),
            system: "qcd-1l".into(),
            fingerprint: pp_hj::cache::v2::Layout::qcd(System::OneLoop).unwrap().fingerprint,
            mass: "top".into(),
            records,
        }],
    };
    let quiet = |_: &str| {};
    // copy from a directory, then present
    let install = directory.join("copied");
    let mut options = FetchOptions::new(install.clone());
    options.source = FetchSource::Directory(source.clone());
    let done = fetch::fetch(&manifest, &options, &quiet).unwrap();
    assert_eq!(done[0].action, "installed");
    assert_eq!(pp_hj::masters::release::sha256_file(&install.join(name)).unwrap(), sha256);
    assert_eq!(fetch::fetch(&manifest, &options, &quiet).unwrap()[0].action, "present");
    // the dry run does nothing
    let mut dry = FetchOptions::new(directory.join("dry"));
    dry.dry_run = true;
    assert_eq!(fetch::fetch(&manifest, &dry, &quiet).unwrap()[0].action, "would-install");
    assert!(!directory.join("dry").exists());
    // curl over file://, resuming a partial download
    if std::process::Command::new("curl").arg("--version").output().is_ok() {
        let target = directory.join("curl");
        std::fs::create_dir_all(&target).unwrap();
        let head = std::fs::read(source.join(name)).unwrap();
        std::fs::write(target.join(format!("{name}.part")), &head[..head.len() / 3]).unwrap();
        let mut options = FetchOptions::new(target.clone());
        options.source = FetchSource::Url(format!("file://{}", source.display()));
        assert_eq!(fetch::fetch(&manifest, &options, &quiet).unwrap()[0].action, "installed");
        assert_eq!(pp_hj::masters::release::sha256_file(&target.join(name)).unwrap(), sha256);
        assert!(!target.join(format!("{name}.part")).exists());
    }
    // a file that does not match the manifest is refused and not installed
    let mut wrong = manifest.clone();
    wrong.assets[0].sha256 = "0".repeat(64);
    let mut options = FetchOptions::new(directory.join("wrong"));
    options.source = FetchSource::Directory(source.clone());
    let error = fetch::fetch(&wrong, &options, &quiet).unwrap_err();
    assert!(error.to_string().contains("SHA-256"), "{error}");
    assert!(!directory.join("wrong").join(name).exists());
    assert!(!directory.join("wrong").join(format!("{name}.part")).exists());
    // an asset that is not in the manifest
    options.only = vec!["qcd-9l-top.pphj".into()];
    assert!(fetch::fetch(&manifest, &options, &quiet).is_err());
    std::fs::remove_dir_all(&directory).ok();
}

// -------------------------------------------------------------------------------------
// The transport budget, missing banks, the calculator's threads
// -------------------------------------------------------------------------------------

/// An engine that sees only the record of the top bank at (999, 6) of a system, with a
/// transport.
fn one_record_engine(system: System, transport: Arc<dyn MasterTransport>, budget: TransportBudget, tag: &str) -> (MasterEngine, PathBuf) {
    let file = reduced_bank(system, Mass::Top, &[(999, 6)], tag);
    let engine = MasterEngine::new(
        EngineOptions {
            directories: Vec::new(),
            files: vec![file.clone()],
            budget,
            ..EngineOptions::default()
        },
        transport,
    );
    (engine, file)
}

#[test]
fn general_route_transports_stay_within_their_budget() {
    symbolic(|| {
        let general = || -> Arc<dyn MasterTransport> { Arc::new(GeneralRouteTransport::new()) };
        let default = TransportBudget::general_route();
        // far enough from the record at (999, 6) to need several Taylor charts (a
        // neighbouring node needs one)
        let request = VectorRequest {
            system: System::OneLoop,
            mass: Mass::Top,
            point: grid_point(Mass::Top, 2001, 6),
        };
        // the default budget: the transport and its chart count
        let (engine, file) = one_record_engine(System::OneLoop, general(), default, "budget_default");
        let vector = engine.vector(&request).unwrap();
        let VectorOrigin::Transported { charts, .. } = &vector.origin else {
            panic!("{:?}", vector.origin)
        };
        println!("1L top (999, 6) -> (2001, 6): {charts:?}");
        assert!(charts.proposals >= charts.charts && charts.charts > ONE_LOOP_CHART_FACTOR, "{charts:?}");
        assert!(charts.charts <= GENERAL_ROUTE_TRANSPORT_CHARTS * ONE_LOOP_CHART_FACTOR, "{charts:?}");
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
        // fewer charts than the transport needs (one-loop transports may build ten times
        // the budget): Error::Budget, naming the point, the system, the plan and how to
        // raise the budget
        let tight = TransportBudget { charts: 1, ..default };
        let (engine, file) = one_record_engine(System::OneLoop, general(), tight, "budget_charts");
        let error = engine.vector(&request).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        let text = error.to_string();
        let built = format!("built its {ONE_LOOP_CHART_FACTOR} Taylor charts");
        for needle in ["qcd-1l masters of the top loop", &built, "plan: 1 straight segment", "record 0", "--qcd-transport-charts", "qcd_transport_charts"] {
            assert!(text.contains(needle), "{needle}: {text}");
        }
        // remembered: the same request fails at once
        let clock = std::time::Instant::now();
        assert_eq!(engine.vector(&request).unwrap_err().kind(), ErrorKind::Budget);
        assert!(clock.elapsed().as_secs_f64() < 0.1);
        // enough charts: served, with the same values (the counts are deterministic)
        let exact = TransportBudget {
            charts: charts.charts.div_ceil(ONE_LOOP_CHART_FACTOR),
            ..default
        };
        let (engine, exact_file) = one_record_engine(System::OneLoop, general(), exact, "budget_exact");
        let again = engine.vector(&request).unwrap();
        assert_eq!(again.vector.values, vector.vector.values);
        let VectorOrigin::Transported { charts: again_charts, .. } = &again.origin else {
            panic!("{:?}", again.origin)
        };
        assert_eq!(again_charts, charts);
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
        std::fs::remove_dir_all(exact_file.parent().unwrap()).ok();
        // the wall-clock cap: a millisecond stops the transport between its stages
        let capped = TransportBudget { seconds: 1e-3, ..default };
        let (engine, file) = one_record_engine(System::OneLoop, general(), capped, "budget_seconds");
        let error = engine.vector(&request).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        assert!(error.to_string().contains("wall-clock cap"), "{error}");
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
        // an invalid budget
        assert!(TransportBudget { charts: 0, ..TransportBudget::default() }.validate().is_err());
        assert!(TransportBudget { seconds: 0.0, ..TransportBudget::default() }.validate().is_err());
        assert!(TransportBudget::unlimited().validate().is_ok());
    });
}

#[test]
fn the_general_routes_error_kernel_runs_within_the_transports_budget() {
    symbolic(|| {
        // a two-loop transport on the general route with a wall-clock cap of a
        // millisecond: the kernel that carries the source's errors runs first and stops at
        // its first chart (it used to run on the kernel's own budget, then the general
        // route ran its exact preparation of minutes); Error::Budget, not Error::Transport
        let request = VectorRequest {
            system: System::TwoLoop,
            mass: Mass::Top,
            point: grid_point(Mass::Top, 999, 7),
        };
        let capped = TransportBudget {
            seconds: 1e-3,
            ..TransportBudget::general_route()
        };
        let (engine, file) =
            one_record_engine(System::TwoLoop, Arc::new(GeneralRouteTransport::with_workers(4)), capped, "general_error_kernel");
        let clock = std::time::Instant::now();
        let error = engine.vector(&request).unwrap_err();
        let seconds = clock.elapsed().as_secs_f64();
        println!("{seconds:.1} s (the error kernel's construction included): {error}");
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        let text = error.to_string();
        assert!(text.contains("the kernel that carries the source's errors"), "{text}");
        assert!(text.contains("wall-clock cap"), "{text}");
        assert!(seconds < 180.0, "{seconds} s");
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
    });
}

#[test]
fn kernel_transports_stay_within_their_budget() {
    symbolic(|| {
        let kernel: Arc<dyn MasterTransport> = Arc::new(KernelTransport::default());
        // two loops, the next angle: several Taylor charts (the next energy needs one)
        let request = VectorRequest {
            system: System::TwoLoop,
            mass: Mass::Top,
            point: grid_point(Mass::Top, 999, 7),
        };
        // the default budget: the transport and its chart count
        let (engine, file) = one_record_engine(System::TwoLoop, kernel.clone(), TransportBudget::default(), "kernel_budget_default");
        let vector = engine.vector(&request).unwrap();
        let VectorOrigin::Transported { charts, digits, own_error, .. } = &vector.origin else {
            panic!("{:?}", vector.origin)
        };
        println!("2L top kernel (999, 6) -> (999, 7): {charts:?}, {digits} digits, own error {own_error:.1e}");
        assert!(charts.charts >= 2 && charts.proposals >= charts.charts, "{charts:?}");
        assert!(*digits >= 16 && *own_error <= 1e-16, "{digits} {own_error:e}");
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
        // one chart fewer than it needs: Error::Budget, naming the point, the plan and how to
        // raise the budget
        let tight = TransportBudget {
            charts: charts.charts - 1,
            ..TransportBudget::default()
        };
        let (engine, file) = one_record_engine(System::TwoLoop, kernel.clone(), tight, "kernel_budget_charts");
        let error = engine.vector(&request).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        let text = error.to_string();
        let built = format!("built its {} Taylor chart", charts.charts - 1);
        for needle in ["qcd-2l masters of the top loop", &built, "plan: 1 straight segment", "transport 'kernel'", "--qcd-transport-charts"] {
            assert!(text.contains(needle), "{needle}: {text}");
        }
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
        // exactly enough: served, with the same values (the counts are deterministic)
        let exact = TransportBudget {
            charts: charts.charts,
            ..TransportBudget::default()
        };
        let (engine, file) = one_record_engine(System::TwoLoop, kernel.clone(), exact, "kernel_budget_exact");
        let again = engine.vector(&request).unwrap();
        assert_eq!(again.vector.values, vector.vector.values);
        assert_eq!(again.vector.errors, vector.vector.errors);
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
        // the wall-clock cap: a millisecond stops the transport before its second chart
        let capped = TransportBudget {
            seconds: 1e-3,
            ..TransportBudget::default()
        };
        let (engine, file) = one_record_engine(System::TwoLoop, kernel, capped, "kernel_budget_seconds");
        let error = engine.vector(&request).unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        assert!(error.to_string().contains("wall-clock cap"), "{error}");
        std::fs::remove_dir_all(file.parent().unwrap()).ok();
    });
}

#[test]
fn a_budget_failure_is_per_point() {
    symbolic(|| {
        // a millisecond: no transport fits, nodes are served (the general route, whose exact
        // stages take longer than a millisecond whatever the point)
        let provider = GridProvider::new(GridProviderOptions {
            engine: EngineOptions {
                budget: TransportBudget {
                    seconds: 1e-3,
                    ..TransportBudget::general_route()
                },
                ..subset_engine(RegionPolicy::Anywhere)
            },
            transport: QcdTransport::GeneralRoute,
            ..GridProviderOptions::default()
        });
        // g g > H g at one loop beyond eps^0 needs the one-loop masters: at a node from the
        // bank, off the nodes from a transport
        let points = [node(999, 6), (1.0e6, -3.0e5)];
        let results = provider.one_loop(Contribution::TopLoop, Subprocess::GgHg, &batch(&points), &grid_inputs()).unwrap();
        assert!(results[0].is_ok(), "{:?}", results[0]);
        let error = results[1].as_ref().unwrap_err();
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        assert!(error.to_string().contains("at sqrt(s) = 1000.000000 GeV"), "{error}");
        assert!(error.to_string().contains("wall-clock cap of 0.001 s"), "{error}");
        assert!(error.to_string().contains("safety net"), "{error}");
        assert!(!error.to_string().contains("collinear edges"), "{error}");
        // an invalid budget given to the provider or engine directly is invalid input, for
        // the whole call and before any work (not a per-point transport failure)
        let invalid = EngineOptions {
            budget: TransportBudget {
                charts: 0,
                ..TransportBudget::default()
            },
            ..subset_engine(RegionPolicy::Anywhere)
        };
        let provider = GridProvider::new(GridProviderOptions {
            engine: invalid.clone(),
            ..GridProviderOptions::default()
        });
        let error = provider
            .one_loop(Contribution::TopLoop, Subprocess::GgHg, &batch(&points), &grid_inputs())
            .unwrap_err();
        assert_eq!(error.kind(), ErrorKind::InvalidInput, "{error}");
        let engine = MasterEngine::new(invalid, Arc::new(KernelTransport::default()));
        let request = VectorRequest {
            system: System::OneLoop,
            mass: Mass::Top,
            point: grid_point(Mass::Top, 999, 6),
        };
        for _ in 0..2 {
            let error = engine.vector(&request).unwrap_err();
            assert!(matches!(error, Error::InvalidInput(_)), "{error}");
        }
    });
}

#[test]
fn a_missing_bank_fails_the_whole_call() {
    symbolic(|| {
        let empty = std::env::temp_dir().join(format!("pp_hj_qcd_provider_no_banks_{}", std::process::id()));
        std::fs::create_dir_all(&empty).unwrap();
        let options = EngineOptions {
            directories: vec![empty.clone()],
            ..EngineOptions::default()
        };
        let engine = MasterEngine::new(options.clone(), Arc::new(KernelTransport::default()));
        let request = VectorRequest {
            system: System::TwoLoop,
            mass: Mass::Top,
            point: grid_point(Mass::Top, 999, 6),
        };
        let error = engine.vector(&request).unwrap_err();
        assert!(matches!(error, Error::MissingBank(_)), "{error}");
        assert!(error.to_string().contains("pp_hj_cache qcd fetch"), "{error}");
        let provider = GridProvider::new(GridProviderOptions {
            engine: options,
            ..GridProviderOptions::default()
        });
        let error = provider
            .two_loop(Contribution::TopTwoLoopQcd, Subprocess::GgHg, &batch(&[node(999, 6), node(1002, 7)]), &grid_inputs())
            .unwrap_err();
        assert_eq!(error.kind(), ErrorKind::MissingBank, "{error}");
        std::fs::remove_dir_all(&empty).ok();
    });
}

#[test]
fn the_calculator_passes_its_threads_and_budget_to_the_grid_provider() {
    symbolic(|| {
        let one = Calculator::builder().qcd_bank(shipped()).build().unwrap();
        let grid = one.qcd_grid().unwrap();
        assert_eq!(grid.threads(), 1, "threads(1) bounds the transports too");
        assert_eq!(grid.engine().options().budget, TransportBudget::default());
        assert_eq!(grid.engine().transport().name(), "kernel");
        assert_eq!(grid.options().transport, QcdTransport::Kernel);
        // the general route, with its default budget unless one is given
        let general = Calculator::builder().qcd_bank(shipped()).qcd_transport(QcdTransport::GeneralRoute).build().unwrap();
        let grid = general.qcd_grid().unwrap();
        assert_eq!(grid.engine().transport().name(), "general-route");
        assert_eq!(grid.engine().options().budget, TransportBudget::general_route());
        let budget = TransportBudget {
            charts: 50,
            seconds: 120.0,
        };
        let three = Calculator::builder().qcd_bank(shipped()).threads(3).qcd_transport_budget(budget).build().unwrap();
        let grid = three.qcd_grid().unwrap();
        assert_eq!(grid.threads(), 3);
        assert_eq!(grid.engine().options().budget, budget);
        let error = Calculator::builder()
            .qcd_transport_budget(TransportBudget { charts: 0, seconds: 1.0 })
            .build()
            .unwrap_err();
        assert_eq!(error.kind(), ErrorKind::InvalidInput, "{error}");
    });
}

#[test]
fn the_generic_entry_points_follow_the_qcd_output_mode() {
    symbolic(|| {
        // a QCD output mode whose one-loop order is not eps^0 sends g g > H g to the QCD
        // evaluator, which has the electroweak amplitudes at eps^0 only: refused
        // (documented on Calculator::evaluate)
        for output in [QcdOutput::Laurent { order: 1 }, QcdOutput::parse("orders:1,0").unwrap()] {
            let calculator = Calculator::builder()
                .qcd_options(QcdOptions {
                    output,
                    ..QcdOptions::default()
                })
                .qcd_bank(shipped())
                .qcd_region(RegionPolicy::NodesOnly)
                .build()
                .unwrap();
            let points = calculator.invariants(vec![1.0e6], vec![-3.0e5]).unwrap();
            let term = NamedTerm::parse("ew2").unwrap();
            let error = calculator
                .evaluate(std::slice::from_ref(&term), &points, AlphaS::Reference, HelicitySelection::Summed)
                .unwrap_err();
            assert_eq!(error.kind(), ErrorKind::Unsupported, "{output:?}: {error}");
            assert!(error.to_string().contains("eps^"), "{error}");
            println!("{output:?}: {error}");
        }
    });
}

/// The grid's two-loop top record at (450 GeV, z = 0.005) (tests/qcd_data/provider_edge)
/// and an engine over it with a transport and a budget, and the request at the campaign
/// point C4 (450.1 GeV, z = 0.0052): one straight segment of log-distance 0.0013 next to
/// the collinear edge.
fn collinear_edge(transport: Arc<dyn MasterTransport>, budget: TransportBudget) -> (MasterEngine, VectorRequest) {
    let file = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/qcd_data/provider_edge/qcd-2l-top.pphj");
    let engine = MasterEngine::new(
        EngineOptions {
            directories: Vec::new(),
            files: vec![file],
            budget,
            ..EngineOptions::default()
        },
        transport,
    );
    let m2 = Mass::Top.mass_squared();
    let s = &Rational::from((20259001, 100)) / &m2;
    let t = &Rational::from((-243054513, 250000)) / &m2;
    let request = VectorRequest {
        system: System::TwoLoop,
        mass: Mass::Top,
        point: [Mass::Top.pp4(), s, t],
    };
    (engine, request)
}

#[test]
fn the_kernel_serves_the_collinear_edge_within_its_default_budget() {
    symbolic(|| {
        let (engine, request) = collinear_edge(Arc::new(KernelTransport::default()), TransportBudget::default());
        let plan = engine.plan(&request).unwrap();
        assert_eq!((plan.path.len(), plan.crossed), (1, false), "{plan:?}");
        let vector = engine.vector(&request).unwrap();
        let VectorOrigin::Transported { charts, own_error, .. } = &vector.origin else {
            panic!("{:?}", vector.origin)
        };
        println!("C4, two-loop top, kernel: {charts:?}, own error {own_error:.1e}, {:.2} s", vector.seconds.total());
        assert!(charts.charts <= 4, "{charts:?}");
        assert!(vector.vector.errors.iter().flatten().all(|e| e.is_finite()));
    });
}

#[test]
#[ignore = "a two-loop top transport at the grid's collinear edge on the general route, stopped by its default budget: about 25-35 minutes"]
fn a_collinear_edge_general_route_transport_stops_at_its_default_budget() {
    symbolic(|| {
        // RustFlow's general route needs far more Taylor charts there than in the bulk (69
        // minutes without a budget); its default budget stops it
        let (engine, request) = collinear_edge(Arc::new(GeneralRouteTransport::new()), TransportBudget::general_route());
        let plan = engine.plan(&request).unwrap();
        assert_eq!((plan.path.len(), plan.crossed), (1, false), "{plan:?}");
        assert!(plan.distance < 0.002, "{plan:?}");
        let clock = std::time::Instant::now();
        let error = engine.vector(&request).unwrap_err();
        let seconds = clock.elapsed().as_secs_f64();
        println!("C4, two-loop top, default budget: {:.1} minutes: {error}", seconds / 60.0);
        assert_eq!(error.kind(), ErrorKind::Budget, "{error}");
        assert!(error.to_string().contains(&format!("built its {GENERAL_ROUTE_TRANSPORT_CHARTS} Taylor charts")), "{error}");
        assert!(error.to_string().contains("(sqrt(s)/mH, z) = (3.600800, 0.005200)"), "{error}");
    });
}
