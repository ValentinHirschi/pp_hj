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

use pp_hj::cache::v2::{BankFile, Writer};
use pp_hj::masters::System;
use pp_hj::masters::banks::{Mass, grid_mh2};
use pp_hj::masters::release::grid_point;
use pp_hj::masters::singular::{SingularSet, SourceSearch, select_source};
use pp_hj::masters::transport::{GeneralRoute, agreement};
use pp_hj::rustflow::{FlowOptions, Precision, RunContext};
use pp_hj::symbolica::domains::rational::Rational;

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
    // Both sides of the two-loop loci z = (3 -+ sqrt 3)/6 and z = 1/2 (t = u).
    for e in [2001, 2004] {
        for m in [4, 5, 10, 11, 16, 17] {
            points.push((e, m));
        }
    }
    // Both sides of the threshold s = 4 MT^2 (sqrt(s) = 346.1 GeV).
    for e in [345, 348] {
        points.extend([(e, 6), (e, 7)]);
    }
    points
}

/// The exact point at `sqrt(s)` (GeV, as a rational) and `z = -t/(s - mH^2)`.
fn point(mass: Mass, sqrt_s: Rational, z: Rational) -> [Rational; 3] {
    let m2 = mass.mass_squared();
    let s = &sqrt_s * &sqrt_s;
    let t = -(&z * &(&s - &grid_mh2()));
    [mass.pp4(), &s / &m2, &t / &m2]
}

fn rational(n: i64, d: i64) -> Rational {
    Rational::from((n, d))
}

#[test]
fn shipped_subset_has_every_point_and_verifies() {
    for system in System::ALL {
        for mass in Mass::ALL {
            let path = subset(system, mass);
            let bank = BankFile::open(&path).unwrap();
            assert_eq!(bank.layout.fingerprint, system.fingerprint().unwrap());
            let set = SingularSet::of(system).unwrap();
            assert_eq!(bank.layout.cell_polynomials, set.len());
            assert_eq!(bank.layout.cell_set, set.cell_id());
            assert_eq!(bank.layout.masters, system.dimension());
            assert_eq!(bank.layout.orders, 6);
            assert_eq!(bank.len(), subset_points().len());
            for (e, m) in subset_points() {
                let point = grid_point(mass, e, m);
                let index = bank.find(&point).unwrap_or_else(|| panic!("{path:?}: no record at {e} GeV, m = {m}"));
                assert_eq!(bank.index[index].head.point, point.to_vec());
                // The stored cell is the sign vector of the singular set.
                assert_eq!(bank.index[index].head.cell_signs(&bank.layout), set.signs(&point));
            }
            let report = bank.verify().unwrap();
            assert_eq!(report.records, subset_points().len());
            // The conservative accuracy model: the two-loop bottom records are the least
            // accurate, about 11-15 digits in the max(1, |value|) convention.
            let least = *report.verified_digits.keys().next().unwrap();
            assert!(least >= 11, "{path:?}: {least} verified digits");
            // The source of the validation point (sqrt(s) = 1000 GeV, z = 0.3004) is one of
            // its grid neighbours, by a straight segment.
            let plan = select_source(&bank, set, &grid_point(mass, 1000, 6), SourceSearch::default()).unwrap();
            assert!(plan.start == grid_point(mass, 999, 6) || plan.start == grid_point(mass, 1002, 6));
            assert_eq!(plan.path, vec![grid_point(mass, 1000, 6)]);
        }
    }
}

/// The side of z = 1/2 and of z = (3 -+ sqrt 3)/6: records on the wrong side are among the
/// nearest by distance (their segments cross a pole of the two-loop matrices and are
/// refused), the chosen source is on the target's side.
#[test]
fn sources_are_chosen_on_the_targets_side_of_the_two_loop_loci() {
    let set = SingularSet::of(System::TwoLoop).unwrap();
    for mass in Mass::ALL {
        let bank = BankFile::open(&subset(System::TwoLoop, mass)).unwrap();
        let sqrt_s = rational(2002, 1);
        // (z of the target, angle index of the side, angle index of the nearest record).
        for (z, side, wrong) in [
            (rational(4999, 10000), 10, 11),
            (rational(2114, 10000), 5, 4),
            (rational(7886, 10000), 16, 17),
        ] {
            let target = point(mass, sqrt_s.clone(), z.clone());
            let nearest: Vec<usize> = bank.candidates(&target, None).iter().take(4).map(|c| c.0).collect();
            let wrong_points = [grid_point(mass, 2001, wrong), grid_point(mass, 2004, wrong)];
            assert!(
                nearest.iter().any(|&i| wrong_points.iter().any(|p| bank.index[i].head.point == p.to_vec())),
                "{mass:?}, z = {z}: a record across the locus is expected among the four nearest"
            );
            assert!(set.check_segment(&grid_point(mass, 2001, wrong), &target).is_err());
            let plan = select_source(&bank, set, &target, SourceSearch::default()).unwrap();
            assert!(
                plan.start == grid_point(mass, 2001, side) || plan.start == grid_point(mass, 2004, side),
                "{mass:?}, z = {z}: source {:?}",
                plan.start
            );
            assert_eq!(plan.path, vec![target.clone()]);
            assert!(set.check_segment(&plan.start, &target).is_ok());
            assert_eq!(set.signs(&plan.start), set.signs(&target));
        }
        // The review's segment, sqrt(s) = 2001 GeV, m = 10 -> 11, is refused by the exact
        // test, and neither record is a source for the other.
        let a = grid_point(mass, 2001, 10);
        let b = grid_point(mass, 2001, 11);
        let message = set.check_segment(&a, &b).unwrap_err().to_string();
        assert!(message.contains("pp4 - s - 2*t = 0"), "{message}");
        let plan = select_source(&bank, set, &b, SourceSearch::default()).unwrap();
        assert_eq!(plan.distance, 0.0, "a target on a record is its own source");
        assert_eq!(plan.start, b);
    }
}

#[test]
fn sources_across_the_threshold_and_in_empty_cells() {
    for system in System::ALL {
        let set = SingularSet::of(system).unwrap();
        let path = subset(system, Mass::Top);
        let bank = BankFile::open(&path).unwrap();
        // Just above s = 4 MT^2 (346.1 GeV): the source is above it too.
        let target = point(Mass::Top, rational(3465, 10), rational(3, 10));
        let plan = select_source(&bank, set, &target, SourceSearch::default()).unwrap();
        assert_eq!(plan.start[1], grid_point(Mass::Top, 348, 6)[1], "{system}: {:?}", plan.start);
        // A bank with the records below the threshold only: no record in the target's
        // cell; the plan passes the threshold through complex kinematics on the side of
        // s + i0, where sqrt(s - 4) arrives on its principal sheet.
        let directory = std::env::temp_dir().join(format!("pp_hj_qcd_cells_{}_{}", std::process::id(), system.name()));
        std::fs::create_dir_all(&directory).unwrap();
        let below = directory.join("below.pphj");
        pp_hj::masters::release::write_subset(
            &bank,
            &[grid_point(Mass::Top, 345, 6), grid_point(Mass::Top, 345, 7)],
            &below,
        )
        .unwrap();
        let small = BankFile::open(&below).unwrap();
        let plan = select_source(&small, set, &target, SourceSearch::default()).unwrap();
        assert!(plan.is_complex(), "{system}: {plan:?}");
        assert_eq!(plan.bridges.len(), 1);
        assert_eq!((plan.bridges[0].text.as_str(), plan.bridges[0].side), ("s - 4", 1));
        assert_eq!(plan.path.last(), Some(&target));
        assert!(set.check_complex_path(&plan.start, &plan.path, &plan.imaginary).is_ok());
        // A target on a singular locus is refused.
        let on = point(Mass::Top, rational(2002, 1), rational(1, 2));
        if system == System::TwoLoop {
            let message = select_source(&bank, set, &on, SourceSearch::default()).unwrap_err().to_string();
            assert!(message.contains("pp4 - s - 2*t"), "{message}");
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }
}

/// The two-segment branch of `select_source` (a safeguard: in the grid's physical range a
/// same-cell record always has a straight segment). A synthetic one-record bank outside
/// the physical region, where the one-loop locus `4*pp4 + s*t - 4*s - 4*t` is a hyperbola:
/// the straight segment from the record to the target crosses it twice (equal signs at
/// both ends), the path through the waypoint at the record's energy and the target's angle
/// does not.
#[test]
fn a_two_segment_path_around_a_curved_locus_of_one_cell() {
    let set = SingularSet::of(System::OneLoop).unwrap();
    let bank = BankFile::open(&subset(System::OneLoop, Mass::Top)).unwrap();
    let pp4 = rational(12, 23);
    let source = [pp4.clone(), rational(111, 20), rational(58, 5)];
    let target = [pp4.clone(), rational(79, 10), rational(287, 40)];
    assert_eq!(set.signs(&source), set.signs(&target));
    let crossing = set.check_segment(&source, &target).unwrap_err().to_string();
    assert!(crossing.contains("4*pp4 + s*t - 4*s - 4*t"), "{crossing}");
    let directory = std::env::temp_dir().join(format!("pp_hj_qcd_two_segments_{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let path = directory.join("synthetic.pphj");
    let mut record = bank.record(0).unwrap();
    record.point = source.to_vec();
    record.cell = set.signs(&source);
    let mut writer = Writer::create(&path, &bank.layout).unwrap();
    writer.add(&record).unwrap();
    writer.finish().unwrap();
    let synthetic = BankFile::open(&path).unwrap();
    let plan = select_source(&synthetic, set, &target, SourceSearch::default()).unwrap();
    assert_eq!(plan.start, source);
    assert_eq!(plan.path.len(), 2, "{:?}", plan.path);
    assert_eq!(plan.path[1], target);
    let waypoint = &plan.path[0];
    assert_eq!(waypoint[1], source[1], "the waypoint at the record's energy");
    assert_eq!(set.signs(waypoint), set.signs(&target));
    assert!(set.check_segment(&source, waypoint).is_ok() && set.check_segment(waypoint, &target).is_ok());
    // without the detour: the error says that a longer or complex path is needed
    let refused = select_source(&synthetic, set, &target, SourceSearch { direct: 256, detour: 0 })
        .unwrap_err()
        .to_string();
    assert!(refused.contains("one or two straight segments") && refused.contains("longer real path"), "{refused}");
    std::fs::remove_dir_all(&directory).unwrap();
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

/// A two-segment path (energy, then angle) reproduces the diagonal neighbour.
#[test]
fn one_loop_transport_along_a_path() {
    symbolic(|| {
        let mass = Mass::Top;
        let bank = BankFile::open(&subset(System::OneLoop, mass)).unwrap();
        let (a, waypoint, b) = (grid_point(mass, 999, 6), grid_point(mass, 1002, 6), grid_point(mass, 1002, 7));
        let source = bank.record(bank.find(&a).unwrap()).unwrap();
        let target = bank.record(bank.find(&b).unwrap()).unwrap();
        let route = GeneralRoute::at_mass_ratio(System::OneLoop, &mass.pp4()).unwrap();
        let flow = FlowOptions {
            digits: 34,
            guard_digits: 10,
            series_order: 60,
            ..FlowOptions::default()
        };
        let result = route
            .transport_path(&a, &source.coefficients, &[waypoint, b.clone()], &flow, &RunContext::default())
            .unwrap();
        let measured = agreement(&result.values, &target.coefficients, Precision { bits: 256 });
        assert!(measured.digits_master_scale > 26.0, "{:.1} digits", measured.digits_master_scale);
        // A path whose second segment crosses the threshold is refused before any work.
        let below = grid_point(mass, 345, 6);
        let clock = std::time::Instant::now();
        let message = route
            .transport_path(&a, &source.coefficients, &[b, below], &flow, &RunContext::default())
            .unwrap_err()
            .to_string();
        assert!(message.contains("s - 4 = 0"), "{message}");
        assert!(clock.elapsed().as_secs_f64() < 1.0);
    });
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

/// The review's segment, sqrt(s) = 2001 GeV, m = 10 -> 11 across t = u, is refused by the
/// two-loop route at once (the route itself takes about 30 s to build).
#[test]
#[ignore = "slow: builds the two-loop route, run with --include-ignored in a release build"]
fn two_loop_route_refuses_a_segment_across_t_equals_u_before_exact_work() {
    symbolic(|| {
        let mass = Mass::Top;
        let bank = BankFile::open(&subset(System::TwoLoop, mass)).unwrap();
        let (a, b) = (grid_point(mass, 2001, 10), grid_point(mass, 2001, 11));
        let source = bank.record(bank.find(&a).unwrap()).unwrap();
        let route = GeneralRoute::at_mass_ratio(System::TwoLoop, &mass.pp4()).unwrap();
        let clock = std::time::Instant::now();
        let message = route
            .transport(&a, &source.coefficients, &b, &FlowOptions::default(), &RunContext::default())
            .unwrap_err()
            .to_string();
        let seconds = clock.elapsed().as_secs_f64();
        assert!(message.contains("pp4 - s - 2*t = 0"), "{message}");
        assert!(seconds < 1.0, "{seconds} s");
    });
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
        let threshold = [a[0].clone(), Rational::from(4), a[2].clone()];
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
    assert_eq!(text.matches(": ok, 44 records").count(), 4, "{text}");
    let cells: serde_json::Value =
        serde_json::from_str(&run(env!("CARGO_BIN_EXE_pp_hj_cache"), &["qcd", "cells", &files[2]])).unwrap();
    let census = &cells[0]["census"]["cells"];
    assert!(census.as_array().unwrap().len() >= 4, "{census}");
    let total: u64 = census.as_array().unwrap().iter().map(|c| c["records"].as_u64().unwrap()).sum();
    assert_eq!(total, 44);
    // Just below z = 1/2 at 2002 GeV the source is an m = 10 record (z = 0.476), not the
    // nearer m = 11 one across t = u.
    let source: serde_json::Value = serde_json::from_str(&run(
        env!("CARGO_BIN_EXE_pp_hj_cache"),
        &["qcd", "source", &files[2], "--sqrt-s", "2002", "--z", "0.4999"],
    ))
    .unwrap();
    let z = source["source"]["z"].as_f64().unwrap();
    assert!((z - 667.0 / 1400.0).abs() < 1e-12, "{source}");
    assert_eq!(source["path"].as_array().unwrap().len(), 1);
    // On t = u there is no source.
    let on: serde_json::Value = serde_json::from_str(&run(
        env!("CARGO_BIN_EXE_pp_hj_cache"),
        &["qcd", "source", &files[2], "--sqrt-s", "2002", "--z", "0.5"],
    ))
    .unwrap();
    assert!(on["error"].as_str().unwrap().contains("pp4 - s - 2*t"), "{on}");
    // A negative z is a value, not a flag: refused as unphysical.
    let negative: serde_json::Value = serde_json::from_str(&run(
        env!("CARGO_BIN_EXE_pp_hj_cache"),
        &["qcd", "source", &files[2], "--sqrt-s", "2002", "--z", "-0.1"],
    ))
    .unwrap();
    assert!(negative["error"].as_str().is_some(), "{negative}");
    let info: serde_json::Value =
        serde_json::from_str(&run(env!("CARGO_BIN_EXE_pp_hj_cache"), &["qcd", "info", &files[2]])).unwrap();
    assert_eq!(info[0]["layout"]["masters"], 447);
    assert_eq!(info[0]["asset"]["mass"], "top");
    let systems: serde_json::Value =
        serde_json::from_str(&run(env!("CARGO_BIN_EXE_pp_hj_qcd_systems"), &["info"])).unwrap();
    assert_eq!(systems[0]["fingerprint"], System::OneLoop.fingerprint().unwrap());
    assert_eq!(systems[1]["nonzero"]["s"][1], 6970);
    assert_eq!(systems[1]["singular_factors"], 56);
}

/// A QCD bank (schema version 2) placed by mistake in `$PP_HJ_CACHE_DIR` next to the
/// electroweak banks is skipped with a note; the electroweak defaults still load.
#[test]
fn a_qcd_bank_in_the_cache_directory_does_not_break_the_electroweak_defaults() {
    let directory = std::env::temp_dir().join(format!("pp_hj_qcd_misplaced_{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    std::fs::copy(subset(System::OneLoop, Mass::Top), directory.join("qcd-1l-top.pphj")).unwrap();
    let (reports, skipped) = pp_hj::cache::PointBank::new().load_dir_noting(&directory).unwrap();
    assert!(reports.is_empty());
    assert_eq!(skipped.len(), 1);
    assert!(skipped[0].reason.contains("schema version 2 of family qcd-1l"), "{}", skipped[0].reason);
    assert!(pp_hj::cache::PointBank::new().load_dir(&directory).unwrap().is_empty());
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_pp_hj_cache"))
        .args(["defaults", "--json"])
        .env("PP_HJ_CACHE_DIR", &directory)
        .output()
        .unwrap();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("skipped"), "{stderr}");
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(value["skipped"].as_array().unwrap().len(), 1);
    assert!(value["families"][0]["records"].as_u64().unwrap() > 0);
    // pp_hj bank lists it, with a note on standard error.
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_pp_hj"))
        .arg("bank")
        .env("PP_HJ_CACHE_DIR", &directory)
        .output()
        .unwrap();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("skipped:") && stdout.contains("qcd-1l-top.pphj"), "{stdout}");
    assert!(String::from_utf8_lossy(&output.stderr).contains("qcd-1l-top.pphj skipped"));
    // The calculator records it (bank_skipped, a warning), also for an explicit directory.
    let calculator = pp_hj::calculator::Calculator::builder()
        .bank(&directory)
        .default_banks(false)
        .build()
        .unwrap();
    let skipped = calculator.bank_skipped().unwrap();
    assert_eq!(skipped.len(), 1);
    assert!(calculator.warnings().iter().any(|w| w.contains("qcd-1l-top.pphj skipped")), "{:?}", calculator.warnings());
    // pp_hj_cache commands on a directory skip it with a note (here: merge of the shipped
    // planar bank and the QCD bank).
    std::fs::copy(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/planar.pphj"),
        directory.join("planar.pphj"),
    )
    .unwrap();
    let merged = directory.join("merged");
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_pp_hj_cache"))
        .args(["merge"])
        .arg(&directory)
        .arg("--output-dir")
        .arg(&merged)
        .output()
        .unwrap();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    assert!(String::from_utf8_lossy(&output.stderr).contains("qcd-1l-top.pphj skipped"));
    assert!(merged.join("planar.pphj").is_file());
    std::fs::remove_file(directory.join("planar.pphj")).unwrap();
    // a directory with nothing but the QCD bank: an error, not a success with no output
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_pp_hj_cache"))
        .args(["merge"])
        .arg(&directory)
        .arg("--output-dir")
        .arg(directory.join("merged_nothing"))
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("no electroweak point bank"), "{}", String::from_utf8_lossy(&output.stderr));
    // In the qcd/ subdirectory the bank is found by the QCD lookup.
    let qcd = directory.join("qcd");
    std::fs::create_dir_all(&qcd).unwrap();
    std::fs::rename(directory.join("qcd-1l-top.pphj"), qcd.join("qcd-1l-top.pphj")).unwrap();
    let found = pp_hj::masters::banks::bank_files(&[qcd.clone()], System::OneLoop, Mass::Top);
    assert_eq!(found, vec![qcd.join("qcd-1l-top.pphj")]);
    assert!(pp_hj::masters::banks::bank_files(&[qcd], System::TwoLoop, Mass::Top).is_empty());
    let (reports, skipped) = pp_hj::cache::PointBank::new().load_dir_noting(&directory).unwrap();
    assert!(reports.is_empty() && skipped.is_empty());
    std::fs::remove_dir_all(&directory).unwrap();
}
