//! The old Monte Carlo table with the old code's electroweak results:
//! `Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat` of the old
//! plugin, 29,175 rows of 16 momentum components (`g g > H g`, MadGraph order), `G`,
//! `MU_R` and `ME = 2 Re(EW HEFT^*)` (coherent W+Z sum, legacy parameter card, the row's
//! `aS = G^2 / (4 pi)`).
//!
//! The rows are evaluated through [`MatrixElement`] with the HEFT form factors built in
//! and [`EwProvider`] for `EwW` and `EwZ` (wrapped in a recorder that keeps the engine's
//! per-point reports), and compared with the `ME` column.
//!
//! Environment (all optional except where noted):
//!
//! * `PPHJ_TABLE`: the table (default: the unpacked old plugin under
//!   `SCRATCHPAD/old_impl`, read-only);
//! * `PPHJ_EW_BANK`: `legacy` (requires `PPHJ_LEGACY_BANKS`, the directory holding
//!   `legacy_planar.pphj` and `legacy_nonplanar.pphj`) or `shipped` (default `legacy`);
//! * `PPHJ_TABLE_ROWS`: `all` (default), `first:N`, `random:N:SEED`, `range:A:B` or
//!   `list:I,J,...` (zero-based data rows);
//! * `PPHJ_TABLE_TOLERANCE`: amplitude tolerance (default: the engine's, 1e-6);
//! * `PPHJ_TABLE_CONVENTION`: `st` (default, the old code's snapping convention, which the
//!   comparison needs) or `tu` (the provider's default);
//! * `PPHJ_EW_THREADS`: worker threads (default 16; needs `SYMBOLICA_LICENSE` above 1);
//! * `PPHJ_TABLE_OUT`: a file that receives one tab-separated line per row;
//! * `PPHJ_TABLE_MAX_DEVIATION`: the largest admitted `|ME / ME_old - 1|` (default 1e-5),
//!   asserted for every row that is not listed in [`OLD_CODE_OUTLIERS`].
//!
//! Run, e.g.:
//!
//! ```text
//! source SCRATCHPAD/ops/env.sh
//! PPHJ_LEGACY_BANKS=SCRATCHPAD/work/cache PPHJ_TABLE_OUT=/tmp/table.tsv \
//!   cargo test --release -p pp_hj --test ew_table -- --ignored --nocapture
//! ```

use std::sync::{Arc, Mutex};
use std::time::Instant;

use symbolica::domains::float::Complex;

use pp_hj::cache::PointBank;
use pp_hj::ew::engine::{EngineOptions, EwEstimate, SnapConvention};
use pp_hj::ew::provider::EwProvider;
use pp_hj::ew::timing::{peak_resident_bytes, process_cpu_time};
use pp_hj::kinematics::{KinematicsBatch, MomentumBatch};
use pp_hj::matrix_element::{AlphaS, FormFactorProvider, HelicitySelection, MatrixElement, Term};
use pp_hj::params::Parameters;
use pp_hj::{Contribution, FormFactors, Result};

/// Rows at which the old code's value was found to be off (see the round-2 report),
/// zero-based. Empty until such a row is established with an independent check.
const OLD_CODE_OUTLIERS: &[usize] = &[];

const DEFAULT_TABLE: &str = "/shared/vhirschi/t3code/pp_hj/SCRATCHPAD/old_impl/higgsew_zip/\
aschweitzer-higgsew-b117233073e7/Results/cross_sections/MadFKS/sampling_points/\
processed_v3_fm_grid_30k.dat";

struct Table {
    rows: Vec<[f64; 16]>,
    alpha_s: Vec<f64>,
    old: Vec<f64>,
}

fn load(path: &str) -> Table {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text.lines();
    let count: usize = lines.next().unwrap().trim().parse().unwrap();
    let mut table = Table {
        rows: Vec::with_capacity(count),
        alpha_s: Vec::with_capacity(count),
        old: Vec::with_capacity(count),
    };
    for line in lines.filter(|line| !line.trim().is_empty()) {
        let numbers: Vec<f64> = line
            .split_whitespace()
            .map(|token| token.parse().unwrap())
            .collect();
        assert_eq!(numbers.len(), 19);
        table.rows.push(numbers[..16].try_into().unwrap());
        table
            .alpha_s
            .push(numbers[16] * numbers[16] / (4.0 * std::f64::consts::PI));
        assert_eq!(numbers[17], 125.09);
        table.old.push(numbers[18]);
    }
    assert_eq!(table.old.len(), count);
    table
}

fn selection(count: usize) -> Vec<usize> {
    let spec = std::env::var("PPHJ_TABLE_ROWS").unwrap_or_else(|_| "all".into());
    let parts: Vec<&str> = spec.split(':').collect();
    match parts.as_slice() {
        ["all"] => (0..count).collect(),
        ["first", n] => (0..n.parse::<usize>().unwrap().min(count)).collect(),
        ["range", a, b] => (a.parse().unwrap()..b.parse::<usize>().unwrap().min(count)).collect(),
        ["list", list] => list.split(',').map(|i| i.parse().unwrap()).collect(),
        ["random", n, seed] => {
            // A fixed linear congruential sequence: reproducible without a dependency.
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
        _ => panic!("PPHJ_TABLE_ROWS={spec} is not understood"),
    }
}

/// A provider that records the engine's per-point reports and turns failed points into
/// NaN form factors, so that one failing row does not hide the others.
struct Recorder {
    inner: EwProvider,
    estimates: Mutex<Vec<(Contribution, Vec<Result<EwEstimate>>)>>,
}

impl FormFactorProvider<f64> for Recorder {
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        let tolerance = vec![self.inner.engine().options().tolerance; points.len()];
        let results = self.inner.evaluate(contribution, points, &tolerance)?;
        let nan = Complex::new(f64::NAN, f64::NAN);
        let values = results
            .iter()
            .map(|result| match result {
                Ok(estimate) => estimate.form_factors.clone(),
                Err(_) => FormFactors { values: [nan; 4] },
            })
            .collect();
        self.estimates.lock().unwrap().push((contribution, results));
        Ok(values)
    }
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

#[test]
#[ignore = "old Monte Carlo table: about 0.2 CPU-s per row; needs the old plugin's table, \
            PPHJ_LEGACY_BANKS for the legacy banks and SYMBOLICA_LICENSE for threads"]
fn old_monte_carlo_table_interference() {
    let table_path = std::env::var("PPHJ_TABLE").unwrap_or_else(|_| DEFAULT_TABLE.into());
    let table = load(&table_path);
    let rows = selection(table.rows.len());
    let threads: usize = std::env::var("PPHJ_EW_THREADS")
        .ok()
        .map_or(16, |v| v.parse().unwrap());
    // The old code kept s and t when it snapped the mass ratio (see SnapConvention).
    let mut options = EngineOptions {
        threads,
        strict: false,
        snap_convention: SnapConvention::KeepST,
        ..EngineOptions::default()
    };
    if std::env::var("PPHJ_TABLE_CONVENTION").is_ok_and(|v| v == "tu") {
        options.snap_convention = SnapConvention::KeepTU;
    }
    if let Ok(tolerance) = std::env::var("PPHJ_TABLE_TOLERANCE") {
        options.tolerance = tolerance.parse().unwrap();
    }
    let parameters = Parameters::legacy_param_card();
    let bank_kind = std::env::var("PPHJ_EW_BANK").unwrap_or_else(|_| "legacy".into());
    let started = Instant::now();
    let cpu_start = process_cpu_time().unwrap_or_default();
    let bank = PointBank::new();
    match bank_kind.as_str() {
        "legacy" => {
            let directory = std::env::var("PPHJ_LEGACY_BANKS")
                .expect("PPHJ_LEGACY_BANKS must name the directory of the legacy banks");
            for file in ["legacy_planar.pphj", "legacy_nonplanar.pphj"] {
                bank.load(format!("{directory}/{file}")).unwrap();
            }
        }
        "shipped" => {
            bank.load_dir(pp_hj::cache::default_bank_dir()).unwrap();
        }
        other => panic!("PPHJ_EW_BANK={other}"),
    }
    let provider = EwProvider::from_bank(&parameters, Arc::new(bank), options.clone()).unwrap();
    let load_wall = started.elapsed().as_secs_f64();
    let load_cpu = (process_cpu_time().unwrap_or_default() - cpu_start).as_secs_f64();
    println!(
        "bank {bank_kind}, {} rows, threads {} (effective {}), tolerance {:.1e}; load {load_wall:.2} s wall, {load_cpu:.2} s CPU; {:?}",
        rows.len(),
        threads,
        provider.engine().threads(),
        options.tolerance,
        provider.engine().load_times()
    );
    let recorder = Arc::new(Recorder {
        inner: provider,
        estimates: Mutex::new(Vec::new()),
    });
    let engine = MatrixElement::new(parameters.clone())
        .with_provider(Contribution::EwW, recorder.clone())
        .with_provider(Contribution::EwZ, recorder.clone());
    let mut flat = Vec::with_capacity(16 * rows.len());
    for &row in &rows {
        flat.extend_from_slice(&table.rows[row]);
    }
    let momenta = MomentumBatch::from_rows(&flat).unwrap();
    let points = momenta.mandelstam(&parameters.mh2(), &1e-9).unwrap();
    let alpha_s: Vec<f64> = rows.iter().map(|&row| table.alpha_s[row]).collect();
    let wall = Instant::now();
    let cpu_before = process_cpu_time().unwrap_or_default();
    let values = engine
        .evaluate(
            &[Term::ew_heft_interference()],
            &points,
            AlphaS::PerPoint(&alpha_s),
            HelicitySelection::Summed,
        )
        .unwrap()
        .pop()
        .unwrap();
    let wall = wall.elapsed().as_secs_f64();
    let cpu = (process_cpu_time().unwrap_or_default() - cpu_before).as_secs_f64();
    let estimates = std::mem::take(&mut *recorder.estimates.lock().unwrap());
    let find = |contribution| {
        &estimates
            .iter()
            .find(|(c, _)| *c == contribution)
            .expect("both bosons were evaluated")
            .1
    };
    let (w, z) = (find(Contribution::EwW), find(Contribution::EwZ));
    let mut out = std::env::var("PPHJ_TABLE_OUT")
        .ok()
        .map(|path| std::fs::File::create(path).unwrap());
    use std::io::Write;
    if let Some(file) = &mut out {
        writeln!(
            file,
            "row\ts\tt\tu\tpt\tme_old\tme_new\tdeviation\terr_w\terr_z\trung_w\trung_z\tcpu_w\tcpu_z\
             \tsteps_max\tcost_max\tmet\tescalations\tprojections\tcancel_w\tcancel_z\tsame_b\tbits_max\terror"
        )
        .unwrap();
    }
    let maximum: f64 = std::env::var("PPHJ_TABLE_MAX_DEVIATION")
        .ok()
        .map_or(1e-5, |v| v.parse().unwrap());
    let mut deviations = Vec::new();
    let mut failures = Vec::new();
    let mut costs = Vec::new();
    let mut unmet = 0usize;
    let mut rungs = std::collections::BTreeMap::new();
    for (i, &row) in rows.iter().enumerate() {
        let deviation = (values[i] / table.old[row] - 1.0).abs();
        let k = points.get(i);
        let gluon = &table.rows[row][12..16];
        let pt = gluon[1].hypot(gluon[2]);
        let describe = |result: &Result<EwEstimate>| match result {
            Ok(e) => (
                e.relative_error(),
                format!("{:?}", e.rung),
                e.cpu_seconds(),
                e.transports.iter().map(|r| r.steps).max().unwrap_or(0),
                e.transports.iter().map(|r| r.cost).fold(0.0, f64::max),
                e.met,
                e.escalations.len(),
                e.projections,
                e.projection
                    .cancellation_digits
                    .iter()
                    .copied()
                    .fold(0.0, f64::max),
                e.transports.iter().all(|r| r.same_mass_ratio),
                e.transports
                    .iter()
                    .map(|r| r.working_bits)
                    .max()
                    .unwrap_or(0),
                String::new(),
            ),
            Err(error) => (
                f64::NAN,
                "failed".into(),
                0.0,
                0,
                0.0,
                false,
                0,
                0,
                f64::NAN,
                false,
                0,
                error.to_string().replace('\t', " "),
            ),
        };
        let (ew, rw, cw, sw, kw, mw, xw, pw, nw, bw, qw, ew_error) = describe(&w[i]);
        let (ez, rz, cz, sz, kz, mz, xz, pz, nz, bz, qz, ez_error) = describe(&z[i]);
        for result in [&w[i], &z[i]] {
            if let Ok(estimate) = result {
                *rungs.entry(estimate.rung).or_insert(0usize) += 1;
                if !estimate.met {
                    unmet += 1;
                }
            }
        }
        costs.push(cw + cz);
        if let Some(file) = &mut out {
            writeln!(
                file,
                "{row}\t{:.17e}\t{:.17e}\t{:.17e}\t{pt:.6e}\t{:.17e}\t{:.17e}\t{deviation:.3e}\t{ew:.3e}\t{ez:.3e}\t{rw}\t{rz}\t{cw:.4}\t{cz:.4}\t{}\t{:.3}\t{}\t{}\t{}\t{nw:.2}\t{nz:.2}\t{}\t{}\t{}",
                k.s,
                k.t,
                k.u,
                table.old[row],
                values[i],
                sw.max(sz),
                kw.max(kz),
                u8::from(mw && mz),
                xw + xz,
                pw + pz,
                u8::from(bw && bz),
                qw.max(qz),
                if ew_error.is_empty() { ez_error } else { ew_error }
            )
            .unwrap();
        }
        if deviation.is_finite() {
            deviations.push(deviation);
        }
        if !(deviation <= maximum) && !OLD_CODE_OUTLIERS.contains(&row) {
            failures.push((row, deviation));
        }
    }
    deviations.sort_by(f64::total_cmp);
    costs.sort_by(f64::total_cmp);
    let mean_cost = costs.iter().sum::<f64>() / costs.len().max(1) as f64;
    println!(
        "evaluated {} rows in {wall:.1} s wall, {cpu:.1} s process CPU ({:.4} CPU-s and {:.4} wall-s per row); peak memory {:.0} MB",
        rows.len(),
        cpu / rows.len() as f64,
        wall / rows.len() as f64,
        peak_resident_bytes().unwrap_or(0) as f64 / 1e6
    );
    println!(
        "engine CPU per row (W+Z): median {:.4}, mean {mean_cost:.4}, 90% {:.4}, 99% {:.4}, max {:.4}",
        quantile(&costs, 0.5),
        quantile(&costs, 0.9),
        quantile(&costs, 0.99),
        quantile(&costs, 1.0)
    );
    println!(
        "|ME/ME_old - 1|: median {:.2e}, 90% {:.2e}, 99% {:.2e}, max {:.2e}; rungs {rungs:?}; unmet {unmet}; memo {:?}",
        quantile(&deviations, 0.5),
        quantile(&deviations, 0.9),
        quantile(&deviations, 0.99),
        quantile(&deviations, 1.0),
        recorder.inner.engine().memo_stats()
    );
    assert!(
        failures.is_empty(),
        "{} rows deviate by more than {maximum:.1e}: {:?}",
        failures.len(),
        &failures[..failures.len().min(20)]
    );
}
