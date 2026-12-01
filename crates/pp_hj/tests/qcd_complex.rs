//! Paths through complex kinematics ([`pp_hj::masters::singular::complex_path`]): the masters
//! at targets in cells of the singular set that no record shares, transported with the kernel
//! along bridges that pass each locus between the cells on the side of its `+i0` prescription.
//!
//! * By default (the shipped subset, one loop, seconds): the top threshold `s = 4 MT^2`,
//!   crossed in complex kinematics from the record at 345 GeV to the node at 348 GeV, gives
//!   the node's masters within the errors, with the kernel and with the general route (whose
//!   bridge, prepared on its real line and passed through a complex waypoint of the line's
//!   parameter, agrees with its two complex segments prepared on their own lines); on the
//!   other side `sqrt(s - 4)` arrives on its other sheet, which the transport refuses.
//! * Ignored (the full grid in `$PP_HJ_CACHE_DIR/qcd`, two loops):
//!   - `forced_detours_agree_with_real_paths`: at targets on both sides of a cell boundary
//!     with records on both sides (`1 - 6z + 6z^2 = 0` at 2001 GeV for both masses, the branch
//!     locus `(u - mH^2)^2 + 16 MT^2 u = 0` at 300 GeV, the top threshold), a detour through
//!     complex kinematics from the record on the far side gives the masters of the real path
//!     from the record on the near side, within the errors (about 15 minutes on one thread);
//!   - `both_sides_of_a_pole_of_the_equations_agree`: at the formerly refused points the loci
//!     bridged are poles of the differential equations only, not singularities of the
//!     integrals, so the bridge on either side gives the same masters; across the branch locus
//!     of `r20` the other side is refused (about 20 minutes on one thread);
//!   - `points_below_the_grid_are_self_consistent`: L001, L013 (125.02 and 125.60 GeV, no
//!     reference) are served, and the default evaluation agrees with one at a transport
//!     target of `1e-20` within its estimates (about 20 minutes on 8 threads);
//!   - `the_general_route_agrees_through_complex_kinematics`: at the sliver at 346.5 GeV,
//!     `z = 0.0051` (top, across the threshold, the branch locus of `sqrt(s - 4)`) and at B026
//!     (bottom, across `pp4 t u = (t + u)^2` next to the collinear edge) RustFlow's general route
//!     along the same path gives the kernel's masters (`PP_HJ_COMPLEX_GENERAL=S1` or `B026` runs
//!     one; four to six hours of one core per point, most of it the general route's series
//!     transport: six to eleven times the kernel's charts at about 70 seconds each; at L013 and
//!     B029 it did not finish within six hours).
//!
//! ```text
//! cargo test --release -p pp_hj --test qcd_complex -- --ignored --nocapture
//! ```

use std::path::PathBuf;
use std::sync::mpsc;
use std::sync::{Arc, OnceLock};

use pp_hj::Contribution;
use pp_hj::kinematics::KinematicsBatch;
use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;
use pp_hj::masters::engine::{
    EngineOptions, GeneralRouteTransport, MasterEngine, MasterTransport, TransportBudget, TransportJob, TransportOutcome,
    VectorRequest,
};
use pp_hj::masters::kernel::KernelTransport;
use pp_hj::masters::release::grid_point;
use pp_hj::masters::singular::{SideRule, SingularSet, complex_path};
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::provider::{QcdFormFactorProvider, TwoLoopInputs};
use pp_hj::qcd::{Scheme, Subprocess};
use pp_hj::qcd_amplitude::masters::{DiffExpVector, ORDERS};
use pp_hj::symbolica::domains::float::{Complex, Float, RealLike};
use pp_hj::symbolica::domains::rational::Rational;

type Job = Box<dyn FnOnce() + Send>;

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

fn shipped() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd")
}

fn full_grid() -> PathBuf {
    let cache = std::env::var_os("PP_HJ_CACHE_DIR").map(PathBuf::from).expect("set PP_HJ_CACHE_DIR (the full QCD grid)");
    let dir = cache.join("qcd");
    for bank in ["qcd-2l-top.pphj", "qcd-2l-bottom.pphj", "qcd-1l-top.pphj", "qcd-1l-bottom.pphj"] {
        assert!(dir.join(bank).exists(), "{}: the full QCD grid is missing", dir.join(bank).display());
    }
    dir
}

/// `(pp4, s, t)` at `sqrt(s)` (GeV) and `z = -t/(s - mH^2)`, decimals taken exactly, at the
/// grid mass.
fn at(mass: Mass, sqrt_s: &str, z: &str) -> [Rational; 3] {
    let root = pp_hj::params::decimal(sqrt_s).unwrap();
    let s = &(&root * &root) / &mass.mass_squared();
    let z = pp_hj::params::decimal(z).unwrap();
    let t = -(&z * &(&s - &mass.pp4()));
    [mass.pp4(), s, t]
}

/// A vector's values and errors in the layout of a transport, `[order][master]`.
fn layout(vector: &DiffExpVector<Float>) -> (Vec<Vec<Complex<Float>>>, Vec<Vec<f64>>) {
    let values = (0..ORDERS).map(|k| vector.values.iter().map(|s| s[k].clone()).collect()).collect();
    let errors = (0..ORDERS).map(|k| vector.errors.iter().map(|e| e[k]).collect()).collect();
    (values, errors)
}

/// The kernel's transport of a record's vector from `start` along `path` (imaginary parts
/// `imaginary`, empty for a real path).
fn transport(
    kernel: &KernelTransport,
    system: System,
    mass: Mass,
    start: &[Rational; 3],
    source: &DiffExpVector<Float>,
    path: &[[Rational; 3]],
    imaginary: &[[Rational; 3]],
) -> pp_hj::Result<TransportOutcome> {
    let (values, errors) = layout(source);
    kernel.transport(&TransportJob {
        system,
        mass,
        start,
        values: &values,
        errors: &errors,
        path,
        imaginary,
        budget: TransportBudget::default(),
        target: pp_hj::masters::engine::DEFAULT_TRANSPORT_TARGET,
    })
}

/// The largest difference of two tables relative to `max(1, |b|)`, and the largest
/// difference over the sum of their errors.
fn compare(a: &[Vec<Complex<Float>>], ea: &[Vec<f64>], b: &[Vec<Complex<Float>>], eb: &[Vec<f64>]) -> (f64, f64) {
    let (mut worst, mut ratio) = (0.0f64, 0.0f64);
    for k in 0..a.len() {
        for i in 0..a[k].len() {
            let d = (a[k][i].re.clone() - &b[k][i].re).to_f64().hypot((a[k][i].im.clone() - &b[k][i].im).to_f64());
            let scale = b[k][i].re.to_f64().hypot(b[k][i].im.to_f64()).max(1.0);
            worst = worst.max(d / scale);
            let allowed = ea[k][i] + eb[k][i];
            ratio = ratio.max(if allowed > 0.0 { d / allowed } else if d > 0.0 { f64::INFINITY } else { 0.0 });
        }
    }
    (worst, ratio)
}

#[test]
fn the_one_loop_top_threshold_is_crossed_on_its_physical_side() {
    symbolic(|| {
        let engine = MasterEngine::new(
            EngineOptions {
                directories: vec![shipped()],
                ..EngineOptions::default()
            },
            Arc::new(KernelTransport::default()),
        );
        let set = SingularSet::of(System::OneLoop).unwrap();
        let (below, above) = (grid_point(Mass::Top, 345, 6), grid_point(Mass::Top, 348, 6));
        let source = engine.node_vector(System::OneLoop, Mass::Top, &below).unwrap();
        let node = engine.node_vector(System::OneLoop, Mass::Top, &above).unwrap();
        // the straight segment meets s = 4: no real path joins the two records
        assert!(set.check_segment(&below, &above).is_err());
        let path = complex_path(set, &below, &above, 1).unwrap();
        assert_eq!(path.bridges.len(), 1);
        let bridge = &path.bridges[0];
        assert_eq!((bridge.text.as_str(), bridge.side, bridge.rule), ("s - 4", 1, SideRule::Mass));
        assert_eq!(bridge.radicand_of, vec!["r5".to_string()]);
        let kernel = KernelTransport::default();
        let outcome = transport(&kernel, System::OneLoop, Mass::Top, &below, &source, &path.path, &path.imaginary).unwrap();
        assert!(outcome.target_met, "{:?}", outcome.notes);
        let (values, errors) = layout(&node);
        let (worst, ratio) = compare(&outcome.values, &outcome.errors, &values, &errors);
        eprintln!(
            "s + i0 from 345 to 348 GeV: largest difference {worst:.2e} of max(1, |value|), largest difference/estimate {ratio:.3}, {} charts",
            outcome.charts.charts
        );
        assert!(ratio <= 1.0, "{ratio}");
        assert!(worst < 1e-15, "{worst}");
        // the other side of the threshold leaves sqrt(s - 4) on its other sheet
        let mut wrong = path.imaginary.clone();
        for x in wrong[1].iter_mut() {
            *x = -x.clone();
        }
        let error = transport(&kernel, System::OneLoop, Mass::Top, &below, &source, &path.path, &wrong).unwrap_err();
        assert!(error.to_string().contains("root sheet other than the physical one"), "{error}");
        // the general route along the same path (its own pullback of every segment, complex
        // coordinates included, and the roots seeded from segment to segment)
        let (start_values, start_errors) = layout(&source);
        let general = GeneralRouteTransport::new()
            .transport(&TransportJob {
                system: System::OneLoop,
                mass: Mass::Top,
                start: &below,
                values: &start_values,
                errors: &start_errors,
                path: &path.path,
                imaginary: &path.imaginary,
                budget: TransportBudget::general_route(),
                target: pp_hj::masters::engine::DEFAULT_TRANSPORT_TARGET,
            })
            .unwrap();
        let (worst, ratio) = compare(&general.values, &general.errors, &values, &errors);
        eprintln!("the general route: largest difference {worst:.2e} of max(1, |value|), difference/estimate {ratio:.3}");
        assert!(ratio <= 1.0 && worst < 1e-15, "{worst} {ratio}");
        // the general route prepares the bridge once, on the real line between its ends,
        // and passes the vertex as a complex waypoint of the line's parameter; the same path
        // with its two complex segments prepared on their own lines (Gaussian coefficients)
        let route = pp_hj::masters::transport::GeneralRoute::at_mass_ratio(System::OneLoop, &below[0]).unwrap();
        let settings = pp_hj::masters::engine::FlowSettings::default_for(System::OneLoop, Mass::Top);
        let flow = pp_hj::rustflow::FlowOptions {
            digits: settings.digits,
            guard_digits: settings.guard_digits,
            series_order: settings.series_order,
            ..Default::default()
        };
        let context = pp_hj::rustflow::RunContext::default();
        let segments = route
            .transport_complex_segments(&below, &start_values, &path.path, &path.imaginary, &flow, &context)
            .unwrap();
        let none: Vec<Vec<f64>> = general.errors.iter().map(|row| vec![0.0; row.len()]).collect();
        let (worst, _) = compare(&segments.values, &none, &general.values, &none);
        eprintln!("the bridge's segments on their own lines: largest difference {worst:.2e} of max(1, |value|)");
        assert!(worst < 1e-25, "{worst}");
    });
}

#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd); about 15 minutes on one thread"]
fn forced_detours_agree_with_real_paths() {
    let dir = full_grid();
    symbolic(move || {
        let engine = MasterEngine::new(
            EngineOptions {
                directories: vec![dir],
                ..EngineOptions::default()
            },
            Arc::new(KernelTransport::default()),
        );
        let kernel = KernelTransport::default();
        let set = SingularSet::of(System::TwoLoop).unwrap();
        // (mass, the target, its near record (sqrt(s), angle index), the far record across the
        // locus)
        let cases = [
            // 1 - 6z + 6z^2 = 0 at z = 0.2113 (a pole of the equations), both masses
            (Mass::Top, at(Mass::Top, "2001", "0.205"), (2001, 4), (2001, 5)),
            (Mass::Top, at(Mass::Top, "2001", "0.22"), (2001, 5), (2001, 4)),
            (Mass::Bottom, at(Mass::Bottom, "2001", "0.205"), (2001, 4), (2001, 5)),
            (Mass::Bottom, at(Mass::Bottom, "2001", "0.22"), (2001, 5), (2001, 4)),
            // (u - mH^2)^2 + 16 MT^2 u = 0 at u = -545 GeV^2 (z = 0.99267 at 300 GeV): the branch
            // locus of r20
            (Mass::Top, at(Mass::Top, "300", "0.994"), (300, 21), (300, 20)),
            (Mass::Top, at(Mass::Top, "300", "0.991"), (300, 20), (300, 21)),
            // the top threshold s = 4 MT^2 (346.11 GeV): r5
            (Mass::Top, at(Mass::Top, "346.4", "0.28785714285714286"), (348, 6), (345, 6)),
            (Mass::Top, at(Mass::Top, "345.9", "0.28785714285714286"), (345, 6), (348, 6)),
        ];
        let mut failures = Vec::new();
        for (mass, target, near, far) in cases {
            let near = grid_point(mass, near.0, near.1);
            let far = grid_point(mass, far.0, far.1);
            let real = transport(
                &kernel,
                System::TwoLoop,
                mass,
                &near,
                &engine.node_vector(System::TwoLoop, mass, &near).unwrap(),
                std::slice::from_ref(&target),
                &[],
            )
            .unwrap();
            let path = complex_path(set, &far, &target, 1).unwrap();
            let clock = std::time::Instant::now();
            let complex = transport(
                &kernel,
                System::TwoLoop,
                mass,
                &far,
                &engine.node_vector(System::TwoLoop, mass, &far).unwrap(),
                &path.path,
                &path.imaginary,
            )
            .unwrap();
            let (worst, ratio) = compare(&complex.values, &complex.errors, &real.values, &real.errors);
            let line = format!(
                "{} at (sqrt(s), z) = ({:.4}, {:.6}) across {}: largest difference {worst:.2e} of max(1, |value|), \
                 difference/estimate {ratio:.3}; {} charts, {:.0} s ({:.0} s kernels)",
                mass.name(),
                (target[1].to_f64() * mass.mass_squared().to_f64()).sqrt(),
                -target[2].to_f64() / (target[1].to_f64() - target[0].to_f64()),
                path.bridges[0],
                complex.charts.charts,
                clock.elapsed().as_secs_f64(),
                complex.route_seconds
            );
            eprintln!("{line}");
            if ratio > 1.0 || !complex.target_met {
                failures.push(line);
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    });
}

/// A plan's start, path, imaginary parts and whether it serves the crossed target.
type Planned = ([Rational; 3], Vec<[Rational; 3]>, Vec<[Rational; 3]>, bool);

/// The engine's plan to a request: its start, path and imaginary parts as exact numbers.
fn planned(engine: &MasterEngine, request: &VectorRequest) -> Planned {
    let plan = engine.plan(request).unwrap();
    let parse = |p: &[String; 3]| -> [Rational; 3] { std::array::from_fn(|v| pp_hj::cache::parse_rational(&p[v]).unwrap()) };
    (
        parse(&plan.start),
        plan.path.iter().map(parse).collect(),
        plan.imaginary.iter().map(parse).collect(),
        plan.crossed,
    )
}

#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd); about 20 minutes on one thread"]
fn both_sides_of_a_pole_of_the_equations_agree() {
    let dir = full_grid();
    symbolic(move || {
        let engine = MasterEngine::new(
            EngineOptions {
                directories: vec![dir],
                ..EngineOptions::default()
            },
            Arc::new(KernelTransport::default()),
        );
        let kernel = KernelTransport::default();
        let exact = |text: &str| pp_hj::cache::parse_rational(text).unwrap();
        let point = |mass: Mass, s: &str, t: &str| -> [Rational; 3] {
            let m2 = mass.mass_squared();
            [mass.pp4(), &exact(s) / &m2, &exact(t) / &m2]
        };
        // B003 (pp4 t u = (t + u)^2), L001 (s = mH^4/(mH^2 - MB^2)), L009 (1 - 6z + 6z^2 = 0):
        // poles of the equations; B029 top ((u - mH^2)^2 + 16 MT^2 u = 0): the branch locus of r20
        let cases = [
            ("B003", Mass::Bottom, point(Mass::Bottom, "5052951007129/100000000", "-412958749104439119/100000000000000000"), true),
            ("L001", Mass::Bottom, point(Mass::Bottom, "1563027544521/100000000", "-130512209653387751/100000000000000000"), true),
            ("L009", Mass::Top, point(Mass::Top, "391739543881/25000000", "-60685165601100711/25000000000000000"), true),
            ("B029", Mass::Top, point(Mass::Top, "40052025996889/25000000", "-19828368130436075948577/12500000000000000"), false),
        ];
        let mut failures = Vec::new();
        for (name, mass, target, pole) in cases {
            let request = VectorRequest {
                system: System::TwoLoop,
                mass,
                point: target,
            };
            let (start, path, imaginary, _) = planned(&engine, &request);
            assert_eq!(imaginary.len(), path.len(), "{name}: not a path through complex kinematics");
            let source = engine.node_vector(System::TwoLoop, mass, &start).unwrap();
            let prescribed = transport(&kernel, System::TwoLoop, mass, &start, &source, &path, &imaginary).unwrap();
            let mut other = imaginary.clone();
            for point in other.iter_mut() {
                for x in point.iter_mut() {
                    *x = -x.clone();
                }
            }
            let mirrored = transport(&kernel, System::TwoLoop, mass, &start, &source, &path, &other);
            match (pole, mirrored) {
                (true, Ok(mirrored)) => {
                    let (worst, ratio) = compare(&mirrored.values, &mirrored.errors, &prescribed.values, &prescribed.errors);
                    let line = format!(
                        "{name}: both sides agree to {worst:.2e} of max(1, |value|), difference/estimate {ratio:.3}"
                    );
                    eprintln!("{line}");
                    if ratio > 1.0 {
                        failures.push(line);
                    }
                }
                (false, Err(error)) if error.to_string().contains("root sheet other than the physical one") => {
                    eprintln!("{name}: the other side is refused ({error})");
                }
                (pole, other) => failures.push(format!("{name} (a pole: {pole}): {:?}", other.map(|o| o.charts))),
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    });
}

#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd); about 20 minutes on 8 threads"]
fn points_below_the_grid_are_self_consistent() {
    let dir = full_grid();
    let threads = if pp_hj::symbolic_guard::is_licensed() { Some(8) } else { None };
    let provider = |target: f64| {
        GridProvider::new(GridProviderOptions {
            engine: EngineOptions {
                directories: vec![dir.clone()],
                transport_target: target,
                ..EngineOptions::default()
            },
            threads,
            ..GridProviderOptions::default()
        })
    };
    let (default, tight) = (provider(pp_hj::masters::engine::DEFAULT_TRANSPORT_TARGET), provider(1e-20));
    let pieces = [
        Contribution::TopTwoLoopQcd,
        Contribution::TopTwoLoopTopBubble,
        Contribution::TopTwoLoopBottomBubble,
        Contribution::BottomTwoLoopQcd,
        Contribution::BottomTwoLoopBottomBubble,
        Contribution::BottomTwoLoopTopBubble,
    ];
    let inputs = TwoLoopInputs {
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
    };
    let exact = |text: &str| pp_hj::cache::parse_rational(text).unwrap().to_f64();
    let mut worst = (0.0f64, 0.0f64, String::new());
    for (name, s, t, u) in [
        ("L001", "1563027544521/100000000", "-130512209653387751/100000000000000000", "-397032311346612249/100000000000000000"),
        ("L013", "98602908121/6250000", "-46696362716200269/312500000000000", "-636543333799731/312500000000000"),
    ] {
        let batch = KinematicsBatch {
            s: vec![exact(s)],
            t: vec![exact(t)],
            u: vec![exact(u)],
            mh2: MH2,
        };
        for subprocess in Subprocess::ALL {
            let results: Vec<_> = [&default, &tight]
                .into_iter()
                .map(|provider| {
                    provider.prepare(&pieces, subprocess, &batch, &inputs).unwrap();
                    pieces
                        .iter()
                        .map(|&piece| {
                            provider
                                .two_loop(piece, subprocess, &batch, &inputs)
                                .unwrap()
                                .remove(0)
                                .unwrap_or_else(|e| panic!("{name} {subprocess:?} {piece:?}: {e}"))
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
            for (piece, (a, b)) in pieces.iter().zip(results[0].iter().zip(&results[1])) {
                for mu in [62.5f64, 125.0, 250.0] {
                    let log = (mu * mu / MH2).ln();
                    let scale = (-2..=0)
                        .map(|order| a.at(order, log).unwrap().0.iter().map(|z| z.re.hypot(z.im)).fold(0.0, f64::max))
                        .fold(0.0, f64::max);
                    for order in -2..=0 {
                        let ((va, ea), (vb, eb)) = (a.at(order, log).unwrap(), b.at(order, log).unwrap());
                        for i in 0..4 {
                            let d = (va[i].re - vb[i].re).hypot(va[i].im - vb[i].im);
                            if scale == 0.0 {
                                continue;
                            }
                            let allowed = ea[i] + eb[i];
                            assert!(d <= allowed, "{name} {subprocess:?} {piece:?} mu {mu} eps^{order} FF{}: {d:e} > {allowed:e}", i + 1);
                            if d / scale > worst.0 {
                                worst = (d / scale, ea[i] / scale, format!("{name} {subprocess:?} {piece:?} mu {mu} eps^{order} FF{}", i + 1));
                            }
                        }
                    }
                }
            }
        }
    }
    eprintln!(
        "L001, L013: default and tight agree to {:.2e} of the scale (the default's estimate there {:.2e}) at {}",
        worst.0, worst.1, worst.2
    );
}

#[test]
#[ignore = "needs the full QCD grid ($PP_HJ_CACHE_DIR/qcd); the general route takes four to six hours of one core per point"]
fn the_general_route_agrees_through_complex_kinematics() {
    let dir = full_grid();
    symbolic(move || {
        let engine = MasterEngine::new(
            EngineOptions {
                directories: vec![dir],
                ..EngineOptions::default()
            },
            Arc::new(KernelTransport::default()),
        );
        let kernel = KernelTransport::default();
        let general = GeneralRouteTransport::new();
        let exact = |text: &str| pp_hj::cache::parse_rational(text).unwrap();
        let point = |mass: Mass, s: &str, t: &str| -> [Rational; 3] {
            let m2 = mass.mass_squared();
            [mass.pp4(), &exact(s) / &m2, &exact(t) / &m2]
        };
        let names: Vec<String> = std::env::var("PP_HJ_COMPLEX_GENERAL")
            .map(|v| v.split(',').map(String::from).collect())
            .unwrap_or_else(|_| vec!["S1".into(), "B026".into()]);
        let cases = [
            ("S1", Mass::Top, point(Mass::Top, "480249/4", "-21305199/40000")),
            (
                "B026",
                Mass::Bottom,
                point(Mass::Bottom, "38602226398761/100000000", "-37034786077093659656581/100000000000000000"),
            ),
        ];
        let mut failures = Vec::new();
        for (name, mass, target) in cases.into_iter().filter(|c| names.iter().any(|n| n == c.0)) {
            let request = VectorRequest {
                system: System::TwoLoop,
                mass,
                point: target,
            };
            let (start, path, imaginary, _) = planned(&engine, &request);
            let source = engine.node_vector(System::TwoLoop, mass, &start).unwrap();
            let clock = std::time::Instant::now();
            let fast = transport(&kernel, System::TwoLoop, mass, &start, &source, &path, &imaginary).unwrap();
            let kernel_seconds = clock.elapsed().as_secs_f64();
            let (values, errors) = layout(&source);
            let clock = std::time::Instant::now();
            let slow = general
                .transport(&TransportJob {
                    system: System::TwoLoop,
                    mass,
                    start: &start,
                    values: &values,
                    errors: &errors,
                    path: &path,
                    imaginary: &imaginary,
                    budget: TransportBudget {
                        charts: 400,
                        seconds: 12.0 * 3600.0,
                    },
                    target: pp_hj::masters::engine::DEFAULT_TRANSPORT_TARGET,
                })
                .unwrap();
            let (worst, ratio) = compare(&slow.values, &slow.errors, &fast.values, &fast.errors);
            let line = format!(
                "{name}: the general route agrees with the kernel to {worst:.2e} of max(1, |value|), difference/estimate \
                 {ratio:.3}; kernel {kernel_seconds:.0} s, general route {:.0} s ({} charts, stages {:?})",
                clock.elapsed().as_secs_f64(),
                slow.charts.charts,
                slow.seconds
            );
            eprintln!("{line}");
            if ratio > 1.0 {
                failures.push(line);
            }
        }
        assert!(failures.is_empty(), "{failures:#?}");
    });
}
