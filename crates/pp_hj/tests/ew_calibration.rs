//! Calibration of the engine's error estimates on rows of the old Monte Carlo table.
//!
//! For each selected row and boson the production result (at a given tolerance, at the
//! exact point the provider evaluates by default: the legacy card's masses without
//! snapping, the row's `t` and `u`) is compared with a much more precise reference of
//! the same engine: every vector
//! transported by RustFlow's kernel at 24 digits with 14 guard digits in MPFR and
//! projected at 320 bits (its own estimate is about `1e-23` and below). The true error
//! of the production result is the relative difference in the helicity-summed Gram norm;
//! the estimate must bound it.
//!
//! Environment: `PPHJ_LEGACY_BANKS` (directory of the legacy banks, default
//! `SCRATCHPAD/work/cache` in the workspace), `PPHJ_TABLE` (default: the old plugin's
//! table under `SCRATCHPAD/old_impl` in the workspace), `PP_HJ_WORKSPACE` (the directory
//! that holds this checkout next to `SCRATCHPAD`; default: the checkout's parent),
//! `PPHJ_CALIBRATION_ROWS` (default `random:200:11`, same syntax as `ew_table.rs`),
//! `PPHJ_CALIBRATION_TOLERANCES` (comma-separated, default `1e-6,1e-10`),
//! `PPHJ_EW_THREADS` (default 16), `PPHJ_CALIBRATION_OUT` (tab-separated per-row output).

use std::path::{Path, PathBuf};
use std::sync::Arc;

use symbolica::domains::float::{Complex, Float, RealLike};

use pp_hj::cache::PointBank;
use pp_hj::ew::engine::{EngineOptions, EwEngine, KernelSettings};
use pp_hj::ew::projection::Arithmetic;
use pp_hj::ew::transport::EwPoint;
use pp_hj::kinematics::MomentumBatch;
use pp_hj::params::Parameters;

/// The old Monte Carlo table relative to the workspace.
const OLD_TABLE: &str = "SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7/\
Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat";

/// The directory that holds this checkout next to the `SCRATCHPAD` work area:
/// `$PP_HJ_WORKSPACE`, or the parent directory of the checkout.
fn workspace() -> PathBuf {
    std::env::var_os("PP_HJ_WORKSPACE")
        .map(PathBuf::from)
        .unwrap_or_else(|| Path::new(env!("CARGO_MANIFEST_DIR")).join("../../.."))
}

/// The text of the old table: `$PPHJ_TABLE`, or the old plugin's table under the
/// workspace.
fn table_text() -> String {
    let path = std::env::var_os("PPHJ_TABLE")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join(OLD_TABLE));
    std::fs::read_to_string(&path).unwrap_or_else(|e| {
        panic!(
            "{}: {e}; set PPHJ_TABLE to the old plugin's processed_v3_fm_grid_30k.dat, or \
             PP_HJ_WORKSPACE to the directory that holds SCRATCHPAD",
            path.display()
        )
    })
}

/// The legacy banks from `$PPHJ_LEGACY_BANKS`, or from `SCRATCHPAD/work/cache` under the
/// workspace.
fn legacy_bank() -> PointBank {
    let directory = std::env::var_os("PPHJ_LEGACY_BANKS")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join("SCRATCHPAD/work/cache"));
    let bank = PointBank::new();
    for file in ["legacy_planar.pphj", "legacy_nonplanar.pphj"] {
        let path = directory.join(file);
        bank.load(&path).unwrap_or_else(|error| {
            panic!(
                "{}: {error}; set PPHJ_LEGACY_BANKS to the directory of the legacy banks (or \
                 PP_HJ_WORKSPACE to the directory that holds SCRATCHPAD)",
                path.display()
            )
        });
    }
    bank
}

fn rows(count: usize) -> Vec<usize> {
    let spec = std::env::var("PPHJ_CALIBRATION_ROWS").unwrap_or_else(|_| "random:200:11".into());
    let parts: Vec<&str> = spec.split(':').collect();
    match parts.as_slice() {
        ["list", list] => list.split(',').map(|i| i.parse().unwrap()).collect(),
        ["first", n] => (0..n.parse::<usize>().unwrap().min(count)).collect(),
        ["random", n, seed] => {
            let n: usize = n.parse().unwrap();
            let mut state: u64 = seed.parse().unwrap();
            let mut chosen = std::collections::BTreeSet::new();
            while chosen.len() < n.min(count) {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                chosen.insert((state >> 33) as usize % count);
            }
            chosen.into_iter().collect()
        }
        _ => panic!("PPHJ_CALIBRATION_ROWS={spec}"),
    }
}

/// Relative difference in the helicity-summed Gram norm.
fn gram_difference(a: &[Complex<Float>; 4], b: &[Complex<Float>; 4], point: &EwPoint) -> f64 {
    let [s, t, mass] = point.point();
    let u = point.u();
    let weights = pp_hj::tensor::helicity_weights(&pp_hj::kinematics::Mandelstam {
        s: s.to_f64(),
        t: t.to_f64(),
        u: u.to_f64(),
        mh2: mass.to_f64(),
    });
    let (mut difference, mut norm) = (0.0, 0.0);
    for class in &weights {
        let (mut dr, mut di, mut nr, mut ni) = (0.0, 0.0, 0.0, 0.0);
        for i in 0..4 {
            dr += class[i] * (a[i].re.clone() - &b[i].re).to_f64();
            di += class[i] * (a[i].im.clone() - &b[i].im).to_f64();
            nr += class[i] * b[i].re.to_f64();
            ni += class[i] * b[i].im.to_f64();
        }
        difference += dr * dr + di * di;
        norm += nr * nr + ni * ni;
    }
    (difference / norm).sqrt()
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

#[test]
#[ignore = "about 15 CPU-s per row for the MPFR reference; needs the legacy banks"]
fn error_estimates_bound_the_true_error() {
    let text = table_text();
    let lines: Vec<&str> = text
        .lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .collect();
    let selected = rows(lines.len());
    let threads = std::env::var("PPHJ_EW_THREADS")
        .ok()
        .map_or(16, |v| v.parse().unwrap());
    let bank = legacy_bank();
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads,
            checked_fallback: false,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let parameters = Parameters::legacy_param_card();
    let mut points = Vec::new();
    let mut labels = Vec::new();
    for &row in &selected {
        let numbers: Vec<f64> = lines[row]
            .split_whitespace()
            .map(|x| x.parse().unwrap())
            .collect();
        let k = MomentumBatch::from_rows(&numbers[..16])
            .unwrap()
            .mandelstam(&parameters.mh2(), &1e-9)
            .unwrap()
            .get(0);
        for (boson, mv) in [("W", parameters.mw()), ("Z", parameters.mz())] {
            // The production convention: the exact mass ratio, t and u as given.
            points.push(EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv, 0.0).unwrap());
            labels.push((row, boson, k.s, k.t, k.u));
        }
    }
    // The reference: 24 digits where the sources allow, fewer (down to 20) where the
    // propagated source error does not reach 24 (soft and collinear points).
    let mut reference = engine
        .evaluate_fixed(
            &points,
            KernelSettings {
                digits: 24,
                guard_digits: 14,
                series_order: 80,
                max_steps: 800,
            },
            Arithmetic::Multiple(320),
        )
        .unwrap();
    for digits in [22, 20] {
        let missing: Vec<usize> = (0..points.len())
            .filter(|&i| reference[i].is_err())
            .collect();
        if missing.is_empty() {
            break;
        }
        let retry: Vec<EwPoint> = missing.iter().map(|&i| points[i].clone()).collect();
        let again = engine
            .evaluate_fixed(
                &retry,
                KernelSettings {
                    digits,
                    guard_digits: 16,
                    series_order: 80,
                    max_steps: 800,
                },
                Arithmetic::Multiple(320),
            )
            .unwrap();
        for (i, result) in missing.into_iter().zip(again) {
            reference[i] = result;
        }
    }
    let unresolved: Vec<String> = reference
        .iter()
        .zip(&labels)
        .filter_map(|(r, l)| {
            r.as_ref()
                .err()
                .map(|e| format!("row {} {}: {}", l.0, l.1, e))
        })
        .collect();
    println!(
        "reference failed at {} of {} points{}",
        unresolved.len(),
        points.len(),
        unresolved.first().map_or(String::new(), |e| format!(
            ", e.g. {}",
            &e[..e.len().min(300)]
        ))
    );
    let tolerances: Vec<f64> = std::env::var("PPHJ_CALIBRATION_TOLERANCES")
        .unwrap_or_else(|_| "1e-6,1e-10".into())
        .split(',')
        .map(|x| x.parse().unwrap())
        .collect();
    let mut out = std::env::var("PPHJ_CALIBRATION_OUT")
        .ok()
        .map(|p| std::fs::File::create(p).unwrap());
    use std::io::Write;
    if let Some(file) = &mut out {
        writeln!(
            file,
            "row\tboson\ts\tt\tu\ttolerance\ttrue\testimate\tmaster\trounding\treference\tratio\tcpu\tmet\tcancellation"
        )
        .unwrap();
    }
    for tolerance in tolerances {
        let production = engine
            .evaluate(&points, &vec![tolerance; points.len()])
            .unwrap();
        let mut ratios = Vec::new();
        let mut trues = Vec::new();
        let mut estimates = Vec::new();
        let mut skipped = 0usize;
        let mut violations = Vec::new();
        for (i, (production, reference)) in production.iter().zip(&reference).enumerate() {
            let (Ok(production), Ok(reference)) = (production, reference) else {
                skipped += 1;
                continue;
            };
            let truth = gram_difference(
                &production.projection.values,
                &reference.projection.values,
                &points[i],
            );
            let estimate = production.relative_error();
            let ratio = truth / estimate;
            if let Some(file) = &mut out {
                let (row, boson, s, t, u) = labels[i];
                writeln!(
                    file,
                    "{row}\t{boson}\t{s:.17e}\t{t:.17e}\t{u:.17e}\t{tolerance:.1e}\t{truth:.3e}\t{estimate:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{ratio:.3e}\t{:.4}\t{}\t{:.2}",
                    production.projection.master_relative_error,
                    production.projection.rounding_relative_error,
                    reference.relative_error(),
                    production.cpu_seconds(),
                    u8::from(production.met),
                    production
                        .projection
                        .cancellation_digits
                        .iter()
                        .copied()
                        .fold(0.0, f64::max)
                )
                .unwrap();
            }
            // The reference's own estimate limits what can be resolved.
            if truth > estimate + reference.relative_error() {
                violations.push((labels[i].0, labels[i].1, truth, estimate));
            }
            ratios.push(ratio);
            trues.push(truth);
            estimates.push(estimate);
        }
        ratios.sort_by(f64::total_cmp);
        trues.sort_by(f64::total_cmp);
        estimates.sort_by(f64::total_cmp);
        println!(
            "tolerance {tolerance:.0e}: {} points ({skipped} skipped: reference or production failed; production failed at {})",
            ratios.len(),
            production.iter().filter(|r| r.is_err()).count()
        );
        println!(
            "  true error: median {:.2e}, 90% {:.2e}, max {:.2e}; estimate: median {:.2e}, 90% {:.2e}, max {:.2e}",
            quantile(&trues, 0.5),
            quantile(&trues, 0.9),
            quantile(&trues, 1.0),
            quantile(&estimates, 0.5),
            quantile(&estimates, 0.9),
            quantile(&estimates, 1.0)
        );
        println!(
            "  true / estimate: median {:.2e}, 90% {:.2e}, 99% {:.2e}, max {:.2e}",
            quantile(&ratios, 0.5),
            quantile(&ratios, 0.9),
            quantile(&ratios, 0.99),
            quantile(&ratios, 1.0)
        );
        assert!(
            violations.is_empty(),
            "estimates below the true error: {violations:?}"
        );
    }
}

/// Calibration of the displacement bound (`DISPLACEMENT_SENSITIVITY` times the
/// transport cost between the evaluated and the described point) on table rows. With an
/// explicit snapping convention the snapped point is the target and the engine reports
/// only the bound (`FormFactorEvaluation::snapping_shifts`), so this test evaluates both
/// points itself: for both bosons, both snapping conventions and both parameter cards,
/// the snapped point and the point it describes (the requested masses) are evaluated in
/// one batch at tolerance `1e-10`, and the change of the amplitude between them is
/// compared with the cost. The change is taken as the Gram-norm difference of the two
/// results plus both error estimates (an upper bound on the true change), and the test
/// fails when no case could be evaluated.
///
/// Environment as for `error_estimates_bound_the_true_error`, with
/// `PPHJ_CALIBRATION_ROWS` (default `random:300:29`); `PPHJ_CALIBRATION_OUT` receives one
/// line per case.
#[test]
#[ignore = "two production evaluations per case at tolerance 1e-10; needs the legacy banks"]
fn displacement_bound_calibration() {
    use pp_hj::ew::engine::DISPLACEMENT_SENSITIVITY;
    use symbolica::domains::rational::Rational;
    let text = table_text();
    let lines: Vec<&str> = text
        .lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .collect();
    if std::env::var("PPHJ_CALIBRATION_ROWS").is_err() {
        // SAFETY of the test harness: only this test reads the variable here.
        unsafe { std::env::set_var("PPHJ_CALIBRATION_ROWS", "random:300:29") };
    }
    let selected = rows(lines.len());
    let threads = std::env::var("PPHJ_EW_THREADS")
        .ok()
        .map_or(16, |v| v.parse().unwrap());
    let bank = legacy_bank();
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads,
            strict: false,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let mut out = std::env::var("PPHJ_CALIBRATION_OUT")
        .ok()
        .map(|p| std::fs::File::create(p).unwrap());
    use std::io::Write;
    if let Some(file) = &mut out {
        writeln!(
            file,
            "row\tcard\tboson\tconvention\ts\tt\tu\tcost\tdifference\tsnapped_error\tdescribed_error\tchange_over_cost\tbound_over_cost"
        )
        .unwrap();
    }
    let mut largest = (0.0f64, String::new());
    let mut all_ratios = Vec::new();
    for (card, parameters) in [
        ("legacy", Parameters::legacy_param_card()),
        ("default", Parameters::default()),
    ] {
        // Snapped points and the points they describe, in pairs.
        let mut points = Vec::new();
        let mut labels = Vec::new();
        let mut outside = 0usize;
        for &row in &selected {
            let numbers: Vec<f64> = lines[row]
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            let k = MomentumBatch::from_rows(&numbers[..16])
                .unwrap()
                .mandelstam(&parameters.mh2(), &1e-9)
                .unwrap()
                .get(0);
            for (boson, mv) in [("W", parameters.mw()), ("Z", parameters.mz())] {
                let r = |x: f64| Rational::try_from(x).unwrap();
                let snapped = [
                    (
                        "KeepTU",
                        EwPoint::from_invariants(k.s, k.t, k.u, k.mh2, mv * mv, 1e-6).unwrap(),
                    ),
                    (
                        "KeepST",
                        EwPoint::from_rationals(r(k.s), r(k.t), r(k.mh2), r(mv * mv), 1e-6)
                            .unwrap(),
                    ),
                ];
                for (convention, point) in snapped {
                    let described = point.described().expect("a snapped point");
                    if described.check_physical_region().is_err() {
                        outside += 1;
                        continue;
                    }
                    points.push(point);
                    points.push(described);
                    labels.push((row, boson, convention, k.s, k.t, k.u));
                }
            }
        }
        let results = engine
            .evaluate(&points, &vec![1e-10; points.len()])
            .unwrap();
        let mut ratios = Vec::new();
        let mut failed = 0usize;
        for (pair, (row, boson, convention, s, t, u)) in results.chunks(2).zip(&labels) {
            let (Ok(snapped), Ok(described)) = (&pair[0], &pair[1]) else {
                failed += 1;
                continue;
            };
            let displacement = snapped.displacement;
            assert!(!displacement.counted && !displacement.evaluated);
            if !(displacement.cost > 0.0 && displacement.cost.is_finite()) {
                // Another cell (cost infinite): the bound is the whole amplitude.
                failed += 1;
                continue;
            }
            assert_eq!(
                displacement.relative,
                DISPLACEMENT_SENSITIVITY * displacement.cost,
                "row {row}: the reported shift is the bound"
            );
            let difference = gram_difference(
                &snapped.projection.values,
                &described.projection.values,
                &described.point,
            );
            let (snapped_error, described_error) =
                (snapped.relative_error(), described.relative_error());
            let change = difference / displacement.cost;
            let ratio = (difference + snapped_error + described_error) / displacement.cost;
            if let Some(file) = &mut out {
                writeln!(
                    file,
                    "{row}\t{card}\t{boson}\t{convention}\t{s:.17e}\t{t:.17e}\t{u:.17e}\t{:.3e}\t{difference:.3e}\t{snapped_error:.3e}\t{described_error:.3e}\t{change:.3e}\t{ratio:.3e}",
                    displacement.cost,
                )
                .unwrap();
            }
            if ratio > largest.0 {
                largest = (ratio, format!("row {row} {card} {boson} {convention}"));
            }
            ratios.push(ratio);
        }
        ratios.sort_by(f64::total_cmp);
        println!(
            "{card} card: {} cases ({failed} failed, {outside} described points outside the \
             physical region); (change + estimates) / cost: median {:.2e}, 90% {:.2e}, 99% \
             {:.2e}, max {:.2e}",
            ratios.len(),
            quantile(&ratios, 0.5),
            quantile(&ratios, 0.9),
            quantile(&ratios, 0.99),
            quantile(&ratios, 1.0)
        );
        assert!(
            !ratios.is_empty(),
            "{card} card: no case could be evaluated"
        );
        all_ratios.extend(ratios);
    }
    all_ratios.sort_by(f64::total_cmp);
    println!(
        "all {} cases: (change + estimates) / cost median {:.2e}, 99% {:.2e}; largest {:.3} at \
         {}; DISPLACEMENT_SENSITIVITY = {DISPLACEMENT_SENSITIVITY}",
        all_ratios.len(),
        quantile(&all_ratios, 0.5),
        quantile(&all_ratios, 0.99),
        largest.0,
        largest.1
    );
    assert!(largest.0 <= DISPLACEMENT_SENSITIVITY / 2.0);
}
