//! Where the electroweak hot path touches restricted Symbolica state.
//!
//! Without `SYMBOLICA_LICENSE`, Symbolica lets one thread per user use its symbolic
//! kernel: every call that needs a workspace or the global symbol table goes through
//! `LicenseManager::check_impl`, and the first such call of a second thread aborts the
//! process. This probe builds the engine on the main thread, evaluates once there (so
//! that every lazily built structure exists), then repeats the per-point work on a second
//! thread, piece by piece, between calls of the marker `pp_hj_probe_marker(stage)`.
//!
//! Run it under gdb with a breakpoint on `check_impl` whose commands print a backtrace
//! and `return` (skipping the permit), so that every restricted call of the second
//! thread is listed instead of aborting the process:
//!
//! ```text
//! env -u SYMBOLICA_LICENSE SYMBOLICA_LOCK_DIR=$(mktemp -d) gdb -batch -x probe.gdb \
//!     --args target/release/examples/ew_unlicensed_probe
//! ```
//!
//! Without gdb the second thread aborts at the first restricted call (exit 134). This is
//! what `pp_hj::symbolic_guard` prevents in the public entry points: there
//! `EwEngine::evaluate` on the second thread returns `Error::Unsupported` while the main
//! thread (the owner) lives; the probe calls the pieces below the engine directly.

use std::sync::Arc;

use pp_hj::cache::{PointBank, default_bank_dir};
use pp_hj::ew::engine::{EngineOptions, EwEngine};
use pp_hj::ew::germ::{physical_root_sheets, root_germ};
use pp_hj::ew::projection::{Arithmetic, MasterValues};
use pp_hj::ew::seeds::EPSILON_ORDERS;
use pp_hj::ew::transport::{
    EwPoint, NEEDED, boundary_record, cached_boundary_unchecked, coordinates,
};
use symbolica::domains::float::{Complex, Float};
use symbolica::domains::rational::Rational;
use symbolica_amflow::transport_cache::EpsilonRange;
use symbolica_amflow::{FlowOptions, RunContext};

/// Called between the stages of the second thread; a gdb breakpoint target.
#[unsafe(no_mangle)]
#[inline(never)]
pub extern "C" fn pp_hj_probe_marker(stage: u32) {
    std::hint::black_box(stage);
    eprintln!("probe stage {stage}");
}

fn main() {
    let bank = PointBank::new();
    bank.load_dir(default_bank_dir()).expect("shipped bank");
    let engine =
        Arc::new(EwEngine::new(Arc::new(bank), EngineOptions::default()).expect("engine on main"));
    let mh2 = 125.09f64 * 125.09;
    let mw2 = 80.385f64 * 80.385;
    let warm =
        EwPoint::from_invariants(1.0e6, -3.0e5, mh2 - 1.0e6 + 3.0e5, mh2, mw2, 0.0).expect("point");
    let first = engine.evaluate(&[warm], &[1e-6]).expect("main thread");
    eprintln!(
        "main thread: {:?}",
        first[0].as_ref().map(|e| e.relative_error())
    );
    let worker_engine = engine.clone();
    let handle = std::thread::Builder::new()
        .name("probe-worker".into())
        .spawn(move || {
            let engine = worker_engine;
            let (s, t) = (8.0e5, -2.0e5);
            let point = EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mw2, 0.0).expect("point");
            let crossed = point.crossings();
            let (family, crossing) = NEEDED[4];
            let target: [Rational; 3] = crossed[crossing].clone();
            let system = engine.system(family);
            pp_hj_probe_marker(1);
            // Target preparation: cell, sheets, germ, destination atoms.
            let cell = engine.singular(family).cell(&target);
            let sheets = physical_root_sheets(family, &target).expect("sheets");
            let germ = root_germ(system, &sheets).expect("germ");
            pp_hj_probe_marker(2);
            let destination = coordinates(system, &target);
            pp_hj_probe_marker(3);
            // A source from the bank and its conversion.
            let infos = engine.bank().infos(family);
            let info = infos
                .iter()
                .filter(|info| {
                    engine.singular(family).cell(&info.point).ok() == cell.as_ref().ok().copied()
                        && info.root_sheets == sheets
                        && (info.point[2].to_f64() - target[2].to_f64()).abs() < 1e-6
                })
                .min_by(|a, b| {
                    let d = |p: &[Rational; 3]| {
                        (p[0].to_f64() / target[0].to_f64()).ln().abs()
                            + (p[1].to_f64() / target[1].to_f64()).ln().abs()
                    };
                    d(&a.point).total_cmp(&d(&b.point))
                })
                .cloned();
            let Some(info) = info else {
                eprintln!("no source at the stored ratio in the cell: probing the full evaluation");
                pp_hj_probe_marker(9);
                let result = engine.evaluate(&[point], &[1e-6]);
                eprintln!("worker evaluate: {:?}", result.map(|r| r.len()));
                return;
            };
            let record = engine
                .bank()
                .record(&info)
                .expect("record")
                .expect("present");
            pp_hj_probe_marker(4);
            let source = cached_boundary_unchecked(system, &record).expect("conversion");
            pp_hj_probe_marker(5);
            let range = EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1).expect("range");
            let flow = FlowOptions {
                digits: 12,
                guard_digits: 6,
                series_order: 48,
                max_steps: 300,
                workers: 1,
                ..FlowOptions::default()
            };
            let outcome = system.transport().transport_from(
                &source,
                &destination,
                Some(&germ),
                range,
                &flow,
                &RunContext::default(),
            );
            pp_hj_probe_marker(6);
            eprintln!(
                "transport: {:?}",
                outcome
                    .as_ref()
                    .map(|r| r.diagnostics.as_ref().map(|d| d.steps))
            );
            // The write-back conversion of the result.
            if let Ok(result) = &outcome {
                let record = boundary_record(system, &result.boundary);
                eprintln!("boundary_record: {:?}", record.map(|r| r.verified_digits));
            }
            pp_hj_probe_marker(10);
            // The projection with the transported vector in every slot of its family
            // (values are irrelevant: the code path is the same).
            if let Ok(result) = &outcome {
                let planar_zero: Vec<Vec<Complex<Float>>> =
                    vec![vec![Complex::new(Float::new(128), Float::new(128)); 48]; 5];
                let planar_errors: Vec<Vec<Float>> = vec![vec![Float::new(128); 48]; 5];
                let masters: [MasterValues<'_>; 7] = std::array::from_fn(|slot| {
                    if slot < 4 {
                        MasterValues {
                            coefficients: &planar_zero,
                            errors: &planar_errors,
                        }
                    } else {
                        MasterValues {
                            coefficients: &result.boundary.coefficients,
                            errors: result.boundary.accuracy.comparison_errors(),
                        }
                    }
                });
                for arithmetic in [Arithmetic::Double, Arithmetic::Multiple(128)] {
                    let projected = engine.projection().evaluate(
                        point.point(),
                        point.mv2(),
                        &masters,
                        arithmetic,
                    );
                    eprintln!(
                        "projection {arithmetic:?}: {:?}",
                        projected.map(|p| p.relative_error)
                    );
                }
            }
            // The whole production evaluation of a new point.
            pp_hj_probe_marker(7);
            let result = engine.evaluate(&[point], &[1e-6]);
            pp_hj_probe_marker(8);
            eprintln!(
                "worker evaluate: {:?}",
                result.map(|r| r
                    .into_iter()
                    .map(|e| e.map(|e| e.relative_error()))
                    .collect::<Vec<_>>())
            );
        })
        .expect("spawn");
    handle.join().expect("worker");
    eprintln!("probe finished without abort");
}
