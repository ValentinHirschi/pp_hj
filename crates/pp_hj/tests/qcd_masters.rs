//! The master-integral layer of the pure-QCD amplitudes: the shipped differential-equation
//! systems, the shipped subset of the schema-v2 banks of the plugin's grid
//! (`data/cache/qcd`), transports between grid records on RustFlow's general route, and
//! the command-line tools.
//!
//! A transport from one grid record to its neighbour must reproduce the neighbour's stored
//! values. The bank values are rounded 24 bits below their assigned error, so the
//! agreement is limited by that rounding (about 29 digits for the one-loop top record,
//! relative to each master's size) and by the grid's own consistency; the two-loop
//! transports take minutes each and are `#[ignore]`d (`--include-ignored` in a release
//! build).
//!
//! The tests pass with and without `SYMBOLICA_LICENSE`: without a licence every body that
//! uses Symbolica runs on one shared thread ([`symbolic`]).

use std::path::PathBuf;
use std::sync::mpsc;
use std::sync::{Mutex, OnceLock};

use pp_hj::cache::v2::BankFile;
use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;
use pp_hj::masters::release::grid_point;
use pp_hj::masters::transport::{GeneralRoute, agreement};
use pp_hj::rustflow::{FlowOptions, Precision, RunContext};

type Job = Box<dyn FnOnce() + Send>;

fn symbolic<R: Send + 'static>(body: impl FnOnce() -> R + Send + 'static) -> R {
    if pp_hj::symbolic_guard::is_licensed() {
        return body();
    }
    static WORKER: OnceLock<Mutex<mpsc::Sender<Job>>> = OnceLock::new();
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
        Mutex::new(sender)
    });
    let (sender, receiver) = mpsc::channel();
    worker
        .lock()
        .expect("sender")
        .send(Box::new(move || {
            let _ = sender.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(body)));
        }))
        .expect("the Symbolica thread of the tests is running");
    match receiver.recv().expect("the test body reports back") {
        Ok(value) => value,
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

fn subset(system: System, mass: Mass) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../data/cache/qcd")
        .join(format!("{}-{}.pphj", system.name(), mass.name()))
}

/// The grid points of the shipped subset.
fn subset_points() -> Vec<(u32, u32)> {
    let mut points = Vec::new();
    for e in [996, 999, 1002, 1005] {
        for m in 5..=8 {
            points.push((e, m));
        }
    }
    for e in [129, 132] {
        points.extend([(e, 20), (e, 21)]);
    }
    for e in [3009, 3012] {
        points.extend([(e, 10), (e, 11)]);
    }
    for e in [30069, 30099] {
        points.extend([(e, 0), (e, 1)]);
    }
    points
}

#[test]
fn shipped_subset_has_every_point_and_verifies() {
    for system in System::ALL {
        for mass in Mass::ALL {
            let path = subset(system, mass);
            let bank = BankFile::open(&path).unwrap();
            assert_eq!(bank.layout.fingerprint, system.fingerprint().unwrap());
            assert_eq!(bank.layout.masters, system.dimension());
            assert_eq!(bank.layout.orders, 6);
            assert_eq!(bank.len(), subset_points().len());
            for (e, m) in subset_points() {
                let point = grid_point(mass, e, m);
                let index = bank.find(&point).unwrap_or_else(|| panic!("{path:?}: no record at {e} GeV, m = {m}"));
                assert_eq!(bank.index[index].head.point, point.to_vec());
            }
            let report = bank.verify().unwrap();
            assert_eq!(report.records, subset_points().len());
            // The conservative accuracy model: the two-loop bottom records are the least
            // accurate, about 11-15 digits in the max(1, |value|) convention.
            let least = *report.verified_digits.keys().next().unwrap();
            assert!(least >= 11, "{path:?}: {least} verified digits");
            // The nearest record to the validation point (sqrt(s) = 1000 GeV, z = 0.3004)
            // in its cell is one of its grid neighbours.
            let record = bank.record(bank.find(&grid_point(mass, 999, 6)).unwrap()).unwrap();
            let nearest = bank.nearest(&grid_point(mass, 1000, 6), Some(&record.cell), 1);
            let found = &bank.index[nearest[0].0].head.point;
            assert!(found == &grid_point(mass, 999, 6).to_vec() || found == &grid_point(mass, 1002, 6).to_vec());
        }
    }
}

/// Transport the subset record at `from` to `to` and return the agreement with the record
/// stored there, in digits relative to each master's size.
fn transport_digits(system: System, mass: Mass, from: (u32, u32), to: (u32, u32), digits: u32, guard: u32) -> f64 {
    symbolic(move || {
        let bank = BankFile::open(&subset(system, mass)).unwrap();
        let (a, b) = (grid_point(mass, from.0, from.1), grid_point(mass, to.0, to.1));
        let source = bank.record(bank.find(&a).unwrap()).unwrap();
        let target = bank.record(bank.find(&b).unwrap()).unwrap();
        let route = GeneralRoute::at_mass_ratio(system, &mass.pp4()).unwrap();
        let flow = FlowOptions {
            digits,
            guard_digits: guard,
            series_order: 60,
            ..FlowOptions::default()
        };
        let result = route
            .transport(&a, &source.coefficients, &b, &flow, &RunContext::default())
            .unwrap();
        let measured = agreement(&result.values, &target.coefficients, Precision { bits: 256 });
        measured.digits_master_scale
    })
}

#[test]
fn one_loop_transports_reproduce_the_neighbouring_records() {
    for mass in Mass::ALL {
        let bulk = transport_digits(System::OneLoop, mass, (999, 6), (1002, 6), 34, 10);
        assert!(bulk > 26.0, "{mass:?} at 1 TeV: {bulk:.1} digits");
        let angle = transport_digits(System::OneLoop, mass, (999, 6), (999, 7), 34, 10);
        assert!(angle > 26.0, "{mass:?} in the angle: {angle:.1} digits");
        let corner = transport_digits(System::OneLoop, mass, (129, 21), (132, 21), 34, 10);
        assert!(corner > 25.0, "{mass:?} at the corner: {corner:.1} digits");
    }
}

/// About 5-6 minutes per transport in a release build. The bottom-mass segment needs more
/// working digits: at 40 (30 + 10) RustFlow's compilation does not find the poles of a
/// degree-4 factor along it. The bottom records are rounded at about 1e-27 of each master's
/// size (rho = 1.8e-20, 24 guard bits) and the transport amplifies that rounding (23.6
/// digits measured), still far beyond their claimed 11-15 verified digits.
#[test]
#[ignore = "slow: two-loop general-route transports, run with --include-ignored in a release build"]
fn two_loop_transports_reproduce_the_neighbouring_records() {
    let top = transport_digits(System::TwoLoop, Mass::Top, (999, 6), (1002, 6), 30, 10);
    assert!(top > 25.0, "top at 1 TeV: {top:.1} digits");
    let bottom = transport_digits(System::TwoLoop, Mass::Bottom, (999, 6), (1002, 6), 40, 30);
    assert!(bottom > 20.0, "bottom at 1 TeV: {bottom:.1} digits");
}

#[test]
fn a_segment_must_keep_the_fixed_mass_ratio_and_avoid_branch_points() {
    symbolic(|| {
        let route = GeneralRoute::at_mass_ratio(System::OneLoop, &Mass::Top.pp4()).unwrap();
        let bank = BankFile::open(&subset(System::OneLoop, Mass::Top)).unwrap();
        let a = grid_point(Mass::Top, 999, 6);
        let source = bank.record(bank.find(&a).unwrap()).unwrap();
        let flow = FlowOptions::default();
        let bottom = grid_point(Mass::Bottom, 999, 6);
        assert!(route.transport(&a, &source.coefficients, &bottom, &flow, &RunContext::default()).is_err());
        // s = 4 m^2 is a branch point of sqrt(s - 4).
        let threshold = [a[0].clone(), pp_hj::symbolica::domains::rational::Rational::from(4), a[2].clone()];
        assert!(route.transport(&a, &source.coefficients, &threshold, &flow, &RunContext::default()).is_err());
    });
}

fn run(binary: &str, args: &[&str]) -> String {
    let output = std::process::Command::new(binary).args(args).output().expect("run the tool");
    assert!(
        output.status.success(),
        "{binary} {args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).expect("UTF-8")
}

#[test]
fn command_line_tools() {
    let files: Vec<String> = System::ALL
        .iter()
        .flat_map(|&s| Mass::ALL.map(|m| subset(s, m).display().to_string()))
        .collect();
    let mut args = vec!["qcd", "verify"];
    args.extend(files.iter().map(String::as_str));
    let text = run(env!("CARGO_BIN_EXE_pp_hj_cache"), &args);
    assert_eq!(text.matches(": ok, 28 records").count(), 4, "{text}");
    let info: serde_json::Value =
        serde_json::from_str(&run(env!("CARGO_BIN_EXE_pp_hj_cache"), &["qcd", "info", &files[2]])).unwrap();
    assert_eq!(info[0]["layout"]["masters"], 447);
    assert_eq!(info[0]["asset"]["mass"], "top");
    let systems: serde_json::Value =
        serde_json::from_str(&run(env!("CARGO_BIN_EXE_pp_hj_qcd_systems"), &["info"])).unwrap();
    assert_eq!(systems[0]["fingerprint"], System::OneLoop.fingerprint().unwrap());
    assert_eq!(systems[1]["nonzero"]["s"][1], 6970);
}
