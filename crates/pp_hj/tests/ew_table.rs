//! The old Monte Carlo table with the old code's electroweak results:
//! `Results/cross_sections/MadFKS/sampling_points/processed_v3_fm_grid_30k.dat` of the old
//! plugin, 29,175 rows of 16 momentum components (`g g > H g`, MadGraph order), `G`,
//! `MU_R` and `ME = 2 Re(EW HEFT^*)` (coherent W+Z sum, the old plugin's parameter card,
//! the row's `aS = G^2 / (4 pi)`).
//!
//! The rows are evaluated with the old code's inputs (its parameter card,
//! [`old_code::card`]) through [`MatrixElement`] with the HEFT form factors built in and
//! the electroweak engine of an [`EwProvider`] for `EwW` and `EwZ` (wrapped in a recorder
//! that keeps a summary of the engine's per-point reports, including the time of failed
//! points), and compared with the `ME` column.
//!
//! Environment (all optional):
//!
//! * `PP_HJ_WORKSPACE`: the directory that holds this checkout next to the `SCRATCHPAD`
//!   work area (default: the parent directory of the checkout);
//! * `PPHJ_TABLE`: the table (default: the unpacked old plugin under
//!   `SCRATCHPAD/old_impl` in the workspace, read-only);
//! * `PPHJ_EW_BANK`: `full` (the full grid: the directory `PPHJ_FULL_GRID`, default
//!   `SCRATCHPAD/work/full-grid` in the workspace, holding `planar-full.pphj` and
//!   `nonplanar-full.pphj`) or `shipped` (default `full`);
//! * `PPHJ_TABLE_ROWS`: `all` (default), `first:N`, `random:N:SEED`, `range:A:B` or
//!   `list:I,J,...` (zero-based data rows);
//! * `PPHJ_TABLE_TOLERANCE`: amplitude tolerance (default: the engine's, 1e-6);
//! * `PPHJ_TABLE_POINTS`: `old` (default: the electroweak points the old code evaluated,
//!   rebuilt by [`old_code::grid_point`]: its grid's mass ratio with `s` and `t` kept,
//!   which the comparison needs) or `exact` (the points the provider evaluates: the
//!   requested masses, the row's `t` and `u`);
//! * `PPHJ_EW_THREADS`: worker threads (default 16; needs `SYMBOLICA_LICENSE` above 1);
//! * `PPHJ_EW_WORK` and `PPHJ_EW_CAP`: the work budget per point
//!   (`EngineOptions::work_budget`) and the wall-time cap in seconds
//!   (`EngineOptions::escalation_budget`), default the engine's;
//! * `PPHJ_TABLE_CHUNK`: rows per batch (default 2,000; `all`: one batch). The engine
//!   returns a batch's estimates together (several kB per point), so the batch size, not
//!   the engine, sets most of the memory of a run over the whole table; the results do not
//!   depend on it;
//! * `PPHJ_TABLE_OUT`: a file that receives one tab-separated line per row;
//! * `PPHJ_TABLE_MAX_DEVIATION`: the largest admitted `|ME / ME_old - 1|` (default 1e-5),
//!   asserted for every row that is not listed in [`OLD_CODE_OUTLIERS`] or
//!   [`OUTSIDE_SUPPORTED_REGION`] (rows the engine refuses: asserted to be refused).
//!
//! Run, e.g. (from a checkout next to `SCRATCHPAD`):
//!
//! ```text
//! source ../SCRATCHPAD/ops/env.sh
//! PPHJ_TABLE_OUT=table.tsv \
//!   cargo test --release -p pp_hj --test ew_table -- --ignored --nocapture
//! ```

use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use symbolica::domains::float::Complex;

use pp_hj::cache::PointBank;
use pp_hj::ew::engine::{EngineOptions, EwEstimate, PointOutcome, Rung};
use pp_hj::ew::provider::EwProvider;
use pp_hj::ew::timing::{peak_resident_bytes, process_cpu_time};
use pp_hj::kinematics::{KinematicsBatch, MomentumBatch};
use pp_hj::matrix_element::{
    AlphaS, EstimatedFormFactors, FormFactorProvider, HelicitySelection, MatrixElement, Term,
};
use pp_hj::{Contribution, FormFactors, Result};

mod old_code;

/// Rows at which the old code's value was found to be off (see the round-2 report),
/// zero-based. Empty until such a row is established with an independent check.
const OLD_CODE_OUTLIERS: &[usize] = &[];

/// Rows outside the engine's default `SupportedRegion`, zero-based, which it refuses at
/// once. Row 6634 (`(s - mH^2) / s = 2.95e-6`, `min(|t|, |u|) / (s - mH^2) = 2.7e-5`,
/// `s - mH^2 = 0.046` GeV^2) cannot be served: with an unlimited work budget its
/// escalation ladder ends after 204 (W) and 27 (Z) CPU-s with estimates 88 and 173.
const OUTSIDE_SUPPORTED_REGION: &[usize] = &[6634];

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

/// `$PPHJ_TABLE`, or the old plugin's table under the workspace.
fn table_path() -> PathBuf {
    std::env::var_os("PPHJ_TABLE")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join(OLD_TABLE))
}

/// The full grid from `$PPHJ_FULL_GRID`, or from `SCRATCHPAD/work/full-grid` under the
/// workspace.
fn full_grid() -> PointBank {
    let directory = std::env::var_os("PPHJ_FULL_GRID")
        .map(PathBuf::from)
        .unwrap_or_else(|| workspace().join("SCRATCHPAD/work/full-grid"));
    let bank = PointBank::new();
    for file in ["planar-full.pphj", "nonplanar-full.pphj"] {
        let path = directory.join(file);
        bank.load(&path).unwrap_or_else(|error| {
            panic!(
                "{}: {error}; set PPHJ_FULL_GRID to the directory of the full grid (or \
                 PP_HJ_WORKSPACE to the directory that holds SCRATCHPAD)",
                path.display()
            )
        });
    }
    bank
}

/// Which electroweak points the table is evaluated at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum TablePoints {
    /// The points the old code evaluated ([`old_code::grid_point`]).
    Old,
    /// The points the provider evaluates: the requested masses, the row's `t` and `u`.
    Exact,
}

struct Table {
    rows: Vec<[f64; 16]>,
    alpha_s: Vec<f64>,
    old: Vec<f64>,
}

fn load(path: &Path) -> Table {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| {
        panic!(
            "{}: {e}; set PPHJ_TABLE to the old plugin's processed_v3_fm_grid_30k.dat, or \
             PP_HJ_WORKSPACE to the directory that holds SCRATCHPAD",
            path.display()
        )
    });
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

/// What the report needs of one point's outcome. The recorder keeps this instead of the
/// outcome itself (an estimate with its seven vector reports, histories and projection
/// takes several kB), so that the test's memory does not grow with the number of rows
/// and the peak memory it prints is the engine's.
#[derive(Clone, Debug)]
struct Summary {
    relative_error: f64,
    rung: Option<Rung>,
    cpu: f64,
    steps_max: usize,
    cost_max: f64,
    met: bool,
    escalations: usize,
    projections: usize,
    cancellation: f64,
    same_b: bool,
    bits_max: u32,
    displacement: f64,
    /// The failure, or empty.
    error: String,
    /// Refused by the supported region.
    refused: bool,
    work: u64,
}

impl Summary {
    fn of(outcome: &PointOutcome) -> Self {
        match &outcome.result {
            Ok(e) => Summary {
                relative_error: e.relative_error(),
                rung: Some(e.rung),
                cpu: e.cpu_seconds(),
                steps_max: e.transports.iter().map(|r| r.steps).max().unwrap_or(0),
                cost_max: e.transports.iter().map(|r| r.cost).fold(0.0, f64::max),
                met: e.met,
                escalations: e.escalations.len(),
                projections: e.projections,
                cancellation: e
                    .projection
                    .cancellation_digits
                    .iter()
                    .copied()
                    .fold(0.0, f64::max),
                same_b: e.transports.iter().all(|r| r.same_mass_ratio),
                bits_max: e
                    .transports
                    .iter()
                    .map(|r| r.working_bits)
                    .max()
                    .unwrap_or(0),
                displacement: e.displacement.relative,
                error: String::new(),
                refused: false,
                work: outcome.work,
            },
            Err(error) => Summary {
                relative_error: f64::NAN,
                rung: None,
                cpu: outcome.cpu_seconds(),
                steps_max: 0,
                cost_max: 0.0,
                met: false,
                escalations: 0,
                projections: 0,
                cancellation: f64::NAN,
                same_b: false,
                bits_max: 0,
                displacement: f64::NAN,
                error: error.to_string().replace('\t', " "),
                refused: matches!(error, pp_hj::Error::Kinematics(m) if m.contains("SupportedRegion")),
                work: outcome.work,
            },
        }
    }
}

/// A provider that records a summary of the engine's per-point outcomes (with the time
/// of failed points) and turns failed points into NaN form factors, so that one failing
/// row does not hide the others.
struct Recorder {
    inner: EwProvider,
    points: TablePoints,
    estimates: Mutex<Vec<(Contribution, Vec<Summary>)>>,
}

impl Recorder {
    /// The engine's outcomes at its own tolerance, one per point of `batch`.
    fn outcomes(
        &self,
        contribution: Contribution,
        batch: &KinematicsBatch<f64>,
    ) -> Result<Vec<PointOutcome>> {
        let engine = self.inner.engine();
        let mut valid = Vec::new();
        let mut slots = Vec::new();
        let points = match self.points {
            TablePoints::Exact => self.inner.points(contribution, batch)?,
            TablePoints::Old => {
                let mv2 = self.inner.mass_squared(contribution)?;
                (0..batch.len())
                    .map(|i| old_code::try_grid_point_f64(batch.s[i], batch.t[i], batch.mh2, mv2))
                    .collect()
            }
        };
        for point in points {
            slots.push(point.map(|point| {
                valid.push(point);
                valid.len() - 1
            }));
        }
        let tolerance = vec![engine.options().tolerance; valid.len()];
        let mut evaluated: Vec<Option<PointOutcome>> = engine
            .evaluate_outcomes(&valid, &tolerance)?
            .into_iter()
            .map(Some)
            .collect();
        Ok(slots
            .into_iter()
            .map(|slot| match slot {
                Ok(index) => evaluated[index].take().expect("one outcome per point"),
                Err(error) => PointOutcome {
                    result: Err(error),
                    spent: Default::default(),
                    work: 0,
                },
            })
            .collect())
    }
}

impl FormFactorProvider<f64> for Recorder {
    fn form_factors(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
    ) -> Result<Vec<FormFactors<f64>>> {
        let outcomes = self.outcomes(contribution, points)?;
        let nan = Complex::new(f64::NAN, f64::NAN);
        let values = outcomes
            .iter()
            .map(|outcome| match &outcome.result {
                Ok(estimate) => estimate.form_factors.clone(),
                Err(_) => FormFactors { values: [nan; 4] },
            })
            .collect();
        self.estimates
            .lock()
            .unwrap()
            .push((contribution, outcomes.iter().map(Summary::of).collect()));
        Ok(values)
    }

    /// The engine's results at its own tolerance, one per point: a failed point fails
    /// alone (MatrixElement reports it), and the reported error is zero so that
    /// MatrixElement does not re-request (the comparison is at the engine's tolerance).
    fn form_factors_estimated_per_point(
        &self,
        contribution: Contribution,
        points: &KinematicsBatch<f64>,
        _tolerance: &[f64],
    ) -> Result<Vec<Result<EstimatedFormFactors<f64>>>> {
        let outcomes = self.outcomes(contribution, points)?;
        let values = outcomes
            .iter()
            .map(|outcome| match &outcome.result {
                Ok(estimate) => Ok(EstimatedFormFactors {
                    form_factors: estimate.form_factors.clone(),
                    relative_error: 0.0,
                }),
                Err(error) => Err(pp_hj::Error::Cache(error.to_string())),
            })
            .collect();
        self.estimates
            .lock()
            .unwrap()
            .push((contribution, outcomes.iter().map(Summary::of).collect()));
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
            the full grid (PPHJ_TABLE, PPHJ_FULL_GRID or PP_HJ_WORKSPACE) and \
            SYMBOLICA_LICENSE for threads"]
fn old_monte_carlo_table_interference() {
    let table = load(&table_path());
    let rows = selection(table.rows.len());
    let threads: usize = std::env::var("PPHJ_EW_THREADS")
        .ok()
        .map_or(16, |v| v.parse().unwrap());
    let mut options = EngineOptions {
        threads,
        strict: false,
        ..EngineOptions::default()
    };
    let table_points = match std::env::var("PPHJ_TABLE_POINTS").as_deref() {
        Ok("old") | Err(_) => TablePoints::Old,
        Ok("exact") => TablePoints::Exact,
        Ok(other) => panic!("PPHJ_TABLE_POINTS={other}"),
    };
    if let Ok(tolerance) = std::env::var("PPHJ_TABLE_TOLERANCE") {
        options.tolerance = tolerance.parse().unwrap();
    }
    if let Ok(work) = std::env::var("PPHJ_EW_WORK") {
        options.work_budget = work.parse().unwrap();
    }
    if let Ok(cap) = std::env::var("PPHJ_EW_CAP") {
        options.escalation_budget = std::time::Duration::from_secs_f64(cap.parse().unwrap());
    }
    let parameters = old_code::parameters();
    let bank_kind = std::env::var("PPHJ_EW_BANK").unwrap_or_else(|_| "full".into());
    let started = Instant::now();
    let cpu_start = process_cpu_time().unwrap_or_default();
    let bank = match bank_kind.as_str() {
        "full" => full_grid(),
        "shipped" => {
            let bank = PointBank::new();
            bank.load_dir(pp_hj::cache::default_bank_dir()).unwrap();
            bank
        }
        other => panic!("PPHJ_EW_BANK={other}"),
    };
    let provider = EwProvider::from_bank(&parameters, Arc::new(bank), options.clone()).unwrap();
    let load_wall = started.elapsed().as_secs_f64();
    let load_cpu = (process_cpu_time().unwrap_or_default() - cpu_start).as_secs_f64();
    println!(
        "bank {bank_kind}, {} rows, threads {} (effective {}), tolerance {:.1e}, points {table_points:?}; load {load_wall:.2} s wall, {load_cpu:.2} s CPU; {:?}",
        rows.len(),
        threads,
        provider.engine().threads(),
        options.tolerance,
        provider.engine().load_times()
    );
    let recorder = Arc::new(Recorder {
        inner: provider,
        points: table_points,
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
    let chunk = match std::env::var("PPHJ_TABLE_CHUNK").as_deref() {
        Ok("all") => rows.len().max(1),
        Ok(size) => size.parse::<usize>().unwrap().max(1),
        Err(_) => 2000,
    };
    let wall = Instant::now();
    let cpu_before = process_cpu_time().unwrap_or_default();
    let mut values = Vec::with_capacity(rows.len());
    let (mut w, mut z) = (Vec::new(), Vec::new());
    for start in (0..rows.len()).step_by(chunk) {
        let end = (start + chunk).min(rows.len());
        let part = points.select(&(start..end).collect::<Vec<usize>>());
        // The detailed evaluation keeps failed rows as NaN instead of failing the batch.
        values.extend(
            engine
                .evaluate_detailed(
                    &[Term::ew_heft_interference()],
                    &part,
                    AlphaS::PerPoint(&alpha_s[start..end]),
                    HelicitySelection::Summed,
                )
                .unwrap()
                .terms
                .remove(0)
                .values,
        );
        for (contribution, summaries) in std::mem::take(&mut *recorder.estimates.lock().unwrap()) {
            match contribution {
                Contribution::EwW => w.extend(summaries),
                Contribution::EwZ => z.extend(summaries),
                other => panic!("unexpected contribution {other:?}"),
            }
        }
    }
    let wall = wall.elapsed().as_secs_f64();
    let cpu = (process_cpu_time().unwrap_or_default() - cpu_before).as_secs_f64();
    assert_eq!((w.len(), z.len()), (rows.len(), rows.len()));
    let mut out = std::env::var("PPHJ_TABLE_OUT")
        .ok()
        .map(|path| std::fs::File::create(path).unwrap());
    use std::io::Write;
    if let Some(file) = &mut out {
        writeln!(
            file,
            "row\ts\tt\tu\tpt\tme_old\tme_new\tdeviation\terr_w\terr_z\trung_w\trung_z\tcpu_w\tcpu_z\
             \tsteps_max\tcost_max\tmet\tescalations\tprojections\tcancel_w\tcancel_z\tsame_b\tbits_max\tdisp_w\tdisp_z\
             \twork_w\twork_z\terror"
        )
        .unwrap();
    }
    let maximum: f64 = std::env::var("PPHJ_TABLE_MAX_DEVIATION")
        .ok()
        .map_or(1e-5, |v| v.parse().unwrap());
    let mut deviations = Vec::new();
    let mut failures = Vec::new();
    let mut costs = Vec::new();
    let mut works: Vec<u64> = Vec::new();
    let mut outside = Vec::new();
    let mut unmet = 0usize;
    let mut rungs = std::collections::BTreeMap::new();
    for (i, &row) in rows.iter().enumerate() {
        let deviation = (values[i] / table.old[row] - 1.0).abs();
        let k = points.get(i);
        let gluon = &table.rows[row][12..16];
        let pt = gluon[1].hypot(gluon[2]);
        let describe = |s: &Summary| {
            (
                s.relative_error,
                s.rung
                    .map_or_else(|| "failed".to_string(), |r| format!("{r:?}")),
                s.cpu,
                s.steps_max,
                s.cost_max,
                s.met,
                s.escalations,
                s.projections,
                s.cancellation,
                s.same_b,
                s.bits_max,
                s.displacement,
                s.error.clone(),
            )
        };
        let (ew, rw, cw, sw, kw, mw, xw, pw, nw, bw, qw, dw, ew_error) = describe(&w[i]);
        let (ez, rz, cz, sz, kz, mz, xz, pz, nz, bz, qz, dz, ez_error) = describe(&z[i]);
        let (work_w, work_z) = (w[i].work, z[i].work);
        works.push(work_w + work_z);
        for summary in [&w[i], &z[i]] {
            if let Some(rung) = summary.rung {
                *rungs.entry(rung).or_insert(0usize) += 1;
                if !summary.met {
                    unmet += 1;
                }
            }
        }
        costs.push(cw + cz);
        if let Some(file) = &mut out {
            writeln!(
                file,
                "{row}\t{:.17e}\t{:.17e}\t{:.17e}\t{pt:.6e}\t{:.17e}\t{:.17e}\t{deviation:.3e}\t{ew:.3e}\t{ez:.3e}\t{rw}\t{rz}\t{cw:.4}\t{cz:.4}\t{}\t{:.3}\t{}\t{}\t{}\t{nw:.2}\t{nz:.2}\t{}\t{}\t{dw:.3e}\t{dz:.3e}\t{work_w}\t{work_z}\t{}",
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
        let refused = w[i].refused || z[i].refused;
        if refused {
            outside.push(row);
        }
        if deviation.is_finite() {
            deviations.push(deviation);
        }
        let expected_outside = OUTSIDE_SUPPORTED_REGION.contains(&row);
        if refused != expected_outside
            || (!refused && !(deviation <= maximum) && !OLD_CODE_OUTLIERS.contains(&row))
        {
            failures.push((row, deviation));
        }
    }
    deviations.sort_by(f64::total_cmp);
    costs.sort_by(f64::total_cmp);
    works.sort_unstable();
    let mean_cost = costs.iter().sum::<f64>() / costs.len().max(1) as f64;
    println!(
        "evaluated {} rows in {wall:.1} s wall, {cpu:.1} s process CPU ({:.4} CPU-s and {:.4} wall-s per row); peak memory {:.0} MB",
        rows.len(),
        cpu / rows.len() as f64,
        wall / rows.len() as f64,
        peak_resident_bytes().unwrap_or(0) as f64 / 1e6
    );
    println!(
        "engine CPU per row (W+Z, failed points included): median {:.4}, mean {mean_cost:.4}, 90% {:.4}, 99% {:.4}, max {:.4}",
        quantile(&costs, 0.5),
        quantile(&costs, 0.9),
        quantile(&costs, 0.99),
        quantile(&costs, 1.0)
    );
    let work_quantile = |q: f64| {
        if works.is_empty() {
            0
        } else {
            works[((works.len() - 1) as f64 * q).round() as usize]
        }
    };
    println!(
        "outside the supported region (refused at once): {} rows {outside:?}",
        outside.len()
    );
    println!(
        "work units per row (W+Z): median {}, 99% {}, max {}; budget per point {}",
        work_quantile(0.5),
        work_quantile(0.99),
        work_quantile(1.0),
        recorder.inner.engine().options().work_budget
    );
    println!(
        "|ME/ME_old - 1|: median {:.2e}, 90% {:.2e}, 99% {:.2e}, max {:.2e}; above {maximum:.0e}: {} rows; rungs {rungs:?}; unmet {unmet}; memo {:?}",
        quantile(&deviations, 0.5),
        quantile(&deviations, 0.9),
        quantile(&deviations, 0.99),
        quantile(&deviations, 1.0),
        failures.len(),
        recorder.inner.engine().memo_stats()
    );
    assert!(
        failures.is_empty(),
        "{} rows deviate by more than {maximum:.1e}: {:?}",
        failures.len(),
        &failures[..failures.len().min(20)]
    );
}

/// The rows of the table where pp_hj and the old code differ most, checked
/// independently: (a) pp_hj's production value against a much more precise pp_hj
/// reference (every vector by the kernel at 24 digits, or 22/20 where the sources do
/// not allow 24, in MPFR, projected at 320 bits), and (b) `2 Re(EW HEFT^*)` re-evaluated
/// at the old code's own invariants (`(p1 + p2)^2`, `(p1 - pg)^2` in binary64 and
/// `u = mH^2 - s - t`, [`old_code::invariants`]), which is what the old code fed into
/// both amplitudes. The electroweak points are those the old code evaluated
/// ([`old_code::grid_point`]).
///
/// `PPHJ_TABLE_ROWS=list:...` selects the rows (default: the ten largest deviations of
/// the round-2 full run); the full grid is read as in
/// [`old_monte_carlo_table_interference`].
#[test]
#[ignore = "independent check of the worst rows; needs the full grid"]
fn worst_rows_independent_check() {
    use pp_hj::ew::engine::{EwEngine, KernelSettings};
    use pp_hj::ew::projection::Arithmetic;
    use pp_hj::kinematics::PhaseSpacePoint;
    use pp_hj::matrix_element::AmplitudeBatch;
    if std::env::var("PPHJ_TABLE_ROWS").is_err() {
        // SAFETY of the test harness: only this test reads the variable here.
        unsafe {
            std::env::set_var(
                "PPHJ_TABLE_ROWS",
                "list:13265,21307,17360,8062,21226,10718,23961,27891,18574,23930,10624",
            )
        };
    }
    let table = load(&table_path());
    let rows = selection(table.rows.len());
    let bank = full_grid();
    let threads: usize = std::env::var("PPHJ_EW_THREADS")
        .ok()
        .map_or(14, |v| v.parse().unwrap());
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads,
            checked_fallback: false,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let parameters = old_code::parameters();
    let mh2 = parameters.mh2();
    // Production, reference and naive-invariant points for both bosons.
    let mut stable = Vec::new();
    let mut naive = Vec::new();
    let mut points = Vec::new();
    let mut naive_points = Vec::new();
    for &row in &rows {
        let momenta = PhaseSpacePoint::from_slice(&table.rows[row]).unwrap();
        let k = momenta.mandelstam(&mh2).unwrap();
        let old = old_code::invariants(&momenta, mh2);
        for mv in [parameters.mw(), parameters.mz()] {
            points.push(old_code::grid_point_f64(k.s, k.t, mh2, mv * mv));
            naive_points.push(old_code::grid_point_f64(old.s, old.t, mh2, mv * mv));
        }
        stable.push(k);
        naive.push(old);
    }
    let production = engine.evaluate(&points, &vec![1e-6; points.len()]).unwrap();
    let mut reference = vec![];
    for point in &points {
        let mut result = None;
        for digits in [24, 22, 20] {
            let attempt = engine
                .evaluate_fixed(
                    std::slice::from_ref(point),
                    KernelSettings {
                        digits,
                        guard_digits: 16,
                        series_order: 80,
                        max_steps: 800,
                    },
                    Arithmetic::Multiple(320),
                )
                .unwrap()
                .pop()
                .unwrap();
            if attempt.is_ok() {
                result = Some(attempt);
                break;
            }
            result = Some(attempt);
        }
        reference.push(result.unwrap());
    }
    let at_naive = engine
        .evaluate(&naive_points, &vec![1e-8; naive_points.len()])
        .unwrap();
    let interference = |batch: &KinematicsBatch<f64>,
                        w: &FormFactors<f64>,
                        z: &FormFactors<f64>,
                        alpha_s: f64|
     -> f64 {
        let heft = pp_hj::heft::form_factors(&batch.get(0));
        AmplitudeBatch::from_form_factors(
            &parameters,
            batch,
            AlphaS::Constant(alpha_s),
            &[
                (Contribution::EwW, std::slice::from_ref(w)),
                (Contribution::EwZ, std::slice::from_ref(z)),
                (Contribution::Heft, std::slice::from_ref(&heft)),
            ],
        )
        .unwrap()
        .evaluate(&Term::ew_heft_interference(), HelicitySelection::Summed)
        .unwrap()[0]
    };
    println!(
        "row      old ME               pp_hj               |pp/old-1|  |pp/ref-1|  estimate(W,Z)       |naive/old-1| t_naive/t-1"
    );
    for (n, &row) in rows.iter().enumerate() {
        let alpha_s = table.alpha_s[row];
        let k = &stable[n];
        let batch = KinematicsBatch::from_s_t_u(vec![k.s], vec![k.t], vec![k.u], mh2).unwrap();
        fn get(v: &[pp_hj::Result<EwEstimate>], i: usize) -> Option<FormFactors<f64>> {
            v[i].as_ref().ok().map(|e| e.form_factors.clone())
        }
        let (Some(pw), Some(pz)) = (get(&production, 2 * n), get(&production, 2 * n + 1)) else {
            println!("{row}: production failed");
            continue;
        };
        let ours = interference(&batch, &pw, &pz, alpha_s);
        let reference_value = match (get(&reference, 2 * n), get(&reference, 2 * n + 1)) {
            (Some(rw), Some(rz)) => interference(&batch, &rw, &rz, alpha_s),
            _ => f64::NAN,
        };
        let old = &naive[n];
        let naive_batch = KinematicsBatch::from_s_t(vec![old.s], vec![old.t], mh2).unwrap();
        let naive_value = match (get(&at_naive, 2 * n), get(&at_naive, 2 * n + 1)) {
            (Some(nw), Some(nz)) => interference(&naive_batch, &nw, &nz, alpha_s),
            _ => f64::NAN,
        };
        let estimates = (
            production[2 * n]
                .as_ref()
                .map_or(f64::NAN, |e| e.relative_error()),
            production[2 * n + 1]
                .as_ref()
                .map_or(f64::NAN, |e| e.relative_error()),
        );
        println!(
            "{row:<6} {:.15e} {ours:.15e} {:.2e}    {:.2e}    {:.1e}, {:.1e}    {:.2e}    {:.2e}",
            table.old[row],
            (ours / table.old[row] - 1.0).abs(),
            (ours / reference_value - 1.0).abs(),
            estimates.0,
            estimates.1,
            (naive_value / table.old[row] - 1.0).abs(),
            old.t / k.t - 1.0
        );
    }
}

/// Rows where the old code's choice of electroweak point (its grid's mass ratio with `s`
/// and `t` kept, [`old_code::grid_point`], which moves `u` by `(b_grid - b) mV^2`) changes
/// `2 Re(EW HEFT^*)` by more than the precision target: for each row the production value
/// at the old code's point (which reproduces the old code), the exact production value
/// (the provider's point: the requested masses, the row's `t` and `u`) and a precise
/// reference (kernel at 22 digits, or 20, in MPFR, projected at 320 bits) at the
/// requested masses with the row's `s` and `t`, all from the full grid with the old
/// code's parameter card.
///
/// `PPHJ_TABLE_ROWS` selects the rows (default: the rows of the round-2 check); the full
/// grid is read as in [`old_monte_carlo_table_interference`]. `PPHJ_TABLE_OUT` receives
/// one line per row; its `disp_w` and `disp_z` columns hold the displacement bound
/// (`DISPLACEMENT_SENSITIVITY` times the transport cost) between the old code's point and
/// the reference point.
#[test]
#[ignore = "precise references at the rows sensitive to the old code's mass ratio; needs the full grid"]
fn grid_ratio_rows_against_exact_references() {
    use pp_hj::ew::engine::{DISPLACEMENT_SENSITIVITY, EwEngine, KernelSettings};
    use pp_hj::ew::projection::Arithmetic;
    use pp_hj::ew::transport::EwPoint;
    use pp_hj::kinematics::PhaseSpacePoint;
    use pp_hj::matrix_element::AmplitudeBatch;
    use symbolica::domains::rational::Rational;
    if std::env::var("PPHJ_TABLE_ROWS").is_err() {
        // SAFETY of the test harness: only this test reads the variable here.
        unsafe { std::env::set_var("PPHJ_TABLE_ROWS", "list:1820,2298,2776,1332") };
    }
    let table = load(&table_path());
    let rows = selection(table.rows.len());
    let bank = full_grid();
    let threads: usize = std::env::var("PPHJ_EW_THREADS")
        .ok()
        .map_or(14, |v| v.parse().unwrap());
    let engine = EwEngine::new(
        Arc::new(bank),
        EngineOptions {
            threads,
            strict: false,
            ..EngineOptions::default()
        },
    )
    .unwrap();
    let parameters = old_code::parameters();
    let mh2 = parameters.mh2();
    let r = |x: f64| Rational::try_from(x).unwrap();
    let mut kinematics = Vec::new();
    let mut old_points = Vec::new();
    let mut exact = Vec::new();
    let mut described = Vec::new();
    for &row in &rows {
        let momenta = PhaseSpacePoint::from_slice(&table.rows[row]).unwrap();
        let k = momenta.mandelstam(&mh2).unwrap();
        for mv in [parameters.mw(), parameters.mz()] {
            old_points.push(old_code::grid_point_f64(k.s, k.t, mh2, mv * mv));
            exact.push(EwPoint::from_invariants(k.s, k.t, k.u, mh2, mv * mv).unwrap());
            // The requested masses with the row's s and t.
            described.push(EwPoint::from_rationals(r(k.s), r(k.t), r(mh2), r(mv * mv)).unwrap());
        }
        kinematics.push(k);
    }
    let tolerance = vec![1e-8; old_points.len()];
    let production_old = engine.evaluate(&old_points, &tolerance).unwrap();
    let production_exact = engine.evaluate(&exact, &tolerance).unwrap();
    // All references at once (points in parallel), the failures again at 20 digits.
    let precise = |digits: u32, points: &[EwPoint]| {
        engine
            .evaluate_fixed(
                points,
                KernelSettings {
                    digits,
                    guard_digits: 16,
                    series_order: 80,
                    max_steps: 800,
                },
                Arithmetic::Multiple(320),
            )
            .unwrap()
    };
    let mut reference = precise(22, &described);
    let missing: Vec<usize> = (0..described.len())
        .filter(|&i| reference[i].is_err())
        .collect();
    if !missing.is_empty() {
        let retry: Vec<EwPoint> = missing.iter().map(|&i| described[i].clone()).collect();
        for (i, result) in missing.into_iter().zip(precise(20, &retry)) {
            reference[i] = result;
        }
    }
    let interference = |batch: &KinematicsBatch<f64>,
                        w: &FormFactors<f64>,
                        z: &FormFactors<f64>,
                        alpha_s: f64|
     -> f64 {
        let heft = pp_hj::heft::form_factors(&batch.get(0));
        AmplitudeBatch::from_form_factors(
            &parameters,
            batch,
            AlphaS::Constant(alpha_s),
            &[
                (Contribution::EwW, std::slice::from_ref(w)),
                (Contribution::EwZ, std::slice::from_ref(z)),
                (Contribution::Heft, std::slice::from_ref(&heft)),
            ],
        )
        .unwrap()
        .evaluate(&Term::ew_heft_interference(), HelicitySelection::Summed)
        .unwrap()[0]
    };
    fn get(v: &[pp_hj::Result<EwEstimate>], i: usize) -> Option<FormFactors<f64>> {
        v[i].as_ref().ok().map(|e| e.form_factors.clone())
    }
    let mut out = std::env::var("PPHJ_TABLE_OUT")
        .ok()
        .map(|path| std::fs::File::create(path).unwrap());
    use std::io::Write;
    if let Some(file) = &mut out {
        writeln!(
            file,
            "row\ts\tt\tu\tme_old\tme_old_point\tme_exact\tme_reference\told_point_vs_old\texact_vs_reference\
             \told_vs_reference\tdisp_w\tdisp_z\testimate_exact_w\testimate_exact_z"
        )
        .unwrap();
    }
    println!(
        "row    |old point/old-1| |exact/ref-1| |old/ref-1|  displacement(W,Z)    estimate exact(W,Z)"
    );
    let mut attributed = 0;
    for (n, &row) in rows.iter().enumerate() {
        let alpha_s = table.alpha_s[row];
        let k = &kinematics[n];
        let batch = KinematicsBatch::from_s_t_u(vec![k.s], vec![k.t], vec![k.u], mh2).unwrap();
        let value = |v: &[pp_hj::Result<EwEstimate>]| match (get(v, 2 * n), get(v, 2 * n + 1)) {
            (Some(w), Some(z)) => interference(&batch, &w, &z, alpha_s),
            _ => f64::NAN,
        };
        let me_old_point = value(&production_old);
        let me_exact = value(&production_exact);
        let me_reference = value(&reference);
        let old = table.old[row];
        let old_point_vs_old = (me_old_point / old - 1.0).abs();
        let exact_vs_reference = (me_exact / me_reference - 1.0).abs();
        let old_vs_reference = (old / me_reference - 1.0).abs();
        let displacement = |i: usize| {
            DISPLACEMENT_SENSITIVITY * engine.displacement_cost(&old_points[i], &described[i])
        };
        let estimate = |i: usize| {
            production_exact[i]
                .as_ref()
                .map_or(f64::NAN, |e| e.relative_error())
        };
        if old_vs_reference > 1e-5 && old_point_vs_old <= 1e-5 && exact_vs_reference <= 1e-6 {
            attributed += 1;
        }
        println!(
            "{row:<6} {old_point_vs_old:.2e}          {exact_vs_reference:.2e}      {old_vs_reference:.2e}     {:.1e}, {:.1e}     {:.1e}, {:.1e}",
            displacement(2 * n),
            displacement(2 * n + 1),
            estimate(2 * n),
            estimate(2 * n + 1)
        );
        if let Some(file) = &mut out {
            writeln!(
                file,
                "{row}\t{:.17e}\t{:.17e}\t{:.17e}\t{old:.17e}\t{me_old_point:.17e}\t{me_exact:.17e}\t{me_reference:.17e}\
                 \t{old_point_vs_old:.3e}\t{exact_vs_reference:.3e}\t{old_vs_reference:.3e}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.3e}",
                k.s,
                k.t,
                k.u,
                displacement(2 * n),
                displacement(2 * n + 1),
                estimate(2 * n),
                estimate(2 * n + 1)
            )
            .unwrap();
        }
    }
    println!(
        "{attributed} of {} rows: the old value is off the reference by more than 1e-5, \
         reproduced at the old code's point, and the exact evaluation agrees with the reference",
        rows.len()
    );
}
