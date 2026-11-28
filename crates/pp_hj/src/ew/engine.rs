//! Production electroweak form factors: RustFlow's canonical kernel over a point bank,
//! a compiled projection, and precision control by escalation.
//!
//! # Pipeline
//!
//! For each requested point (an [`EwPoint`]: one boson, one phase-space point) the seven
//! needed master vectors ([`NEEDED`]) are obtained and projected:
//!
//! 1. **Source selection.** The engine keeps its own index of the [`PointBank`]: for
//!    every record its [`Cell`] (signs of all singular polynomials of the family, see
//!    [`super::cell`]) and its cost coordinates `ln |P_k|`. A target is served only by
//!    records of its cell on its physical root sheets. Records at the target's mass
//!    ratio are preferred ([`EngineOptions::prefer_same_mass_ratio`]), then the smallest
//!    [`transport_cost`]; records beyond [`EngineOptions::max_cost`] are never tried, so a
//!    target the bank cannot serve fails at once with [`Error::Cache`].
//! 2. **Conversion.** A selected record becomes a validated RustFlow `CachedBoundary`
//!    once and is memoised in a bounded, thread-safe map keyed by the record's content
//!    hash ([`EngineOptions::memo_capacity`]).
//! 3. **Transport.** `RustFlow::transport_from` with the double-double kernel
//!    ([`EngineOptions::kernel`]); on a rejected path, a missed accuracy or an exhausted
//!    step budget the next candidate is tried.
//! 4. **Projection** in double-double with the compiled [`Projection`], which bounds the
//!    amplitude's relative error in the helicity-summed Gram norm.
//! 5. **Escalation** while that estimate exceeds the requested tolerance: an MPFR
//!    projection when the projection's own rounding dominates; for the master vectors
//!    whose errors dominate, the MPFR kernel at more digits from the most accurate
//!    sources ([`EngineOptions::escalation`]), then RustFlow's checked transport
//!    ([`EngineOptions::checked_fallback`], the round-1 [`EwEvaluator`]). When the ladder
//!    ends the best value is returned with its honest estimate and
//!    [`EwEstimate::met`] `= false`.
//!
//! Optionally ([`EngineOptions::write_back`]) transported vectors are inserted into the
//! bank, so that later points start nearer; see [`WriteBack`].
//!
//! # Threads and the Symbolica licence
//!
//! The kernel transport creates and normalises Symbolica atoms (destination coordinates,
//! exact segment tests, boundary validation), which an unlicensed Symbolica allows on one
//! thread per user only (a second thread aborts the process). With
//! [`EngineOptions::threads`] `= 1` everything runs on the calling thread. More threads
//! use a private rayon pool when Symbolica is licensed; without a licence the engine
//! clamps to one thread and records a warning ([`EwEngine::warnings`]). The projection
//! and the source selection use no Symbolica state.

use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, OnceLock, RwLock};

use rayon::prelude::*;
use symbolica::atom::{Atom, Symbol};
use symbolica::domains::float::RealLike;
use symbolica::domains::rational::Rational;
use symbolica::license::LicenseManager;
use symbolica_amflow::gg_hg::HiggsJetIntegralSystem;
use symbolica_amflow::transport_cache::{CachedBoundary, EpsilonRange, RootGerm};
use symbolica_amflow::{FlowOptions, RunContext};

use super::cell::{Cell, SingularSet, transport_cost_bounded};
use super::germ::{physical_root_sheets, plugin_kind, root_germ};
use super::projection::{Arithmetic, MasterValues, Projected, Projection, SLOTS};
use super::seeds::EPSILON_ORDERS;
use super::timing::{StageTime, Stopwatch};
use super::transport::{
    EwEvaluator, EwOptions, EwPoint, NAMESPACE, NEEDED, boundary_record, cached_boundary,
    cached_boundary_unchecked, coordinates, duplicate,
};
use super::{BoundarySource, Family};
use crate::cache::{PointBank, RecordInfo};
use crate::types::FormFactors;
use crate::{Error, Result};

pub use super::cell::transport_cost;

/// Decimal digits plus guard digits that select RustFlow's double-double kernel.
const DOUBLE_DOUBLE_DIGITS: u32 = 27;

/// Points per worker thread in one chunk of a batch.
const CHUNK_PER_THREAD: usize = 8;
/// Smallest chunk of a batch.
const MIN_CHUNK: usize = 16;

/// Settings of one kernel rung (RustFlow's `FlowOptions` for `transport_from`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KernelSettings {
    /// Accuracy of the transported masters on RustFlow's scale `max(1, |value|)`,
    /// including the error inherited from the source; the source needs at least this
    /// many verified digits.
    pub digits: u32,
    /// Additional digits of the per-chart error budget `10^-(digits + guard)`.
    /// `digits + guard_digits <= 27` selects double-double arithmetic, more selects MPFR.
    pub guard_digits: u32,
    /// Largest Taylor order of a chart.
    pub series_order: usize,
    /// Largest number of accepted plus rejected steps of one transport.
    pub max_steps: usize,
}

impl KernelSettings {
    fn flow_options(&self) -> FlowOptions {
        FlowOptions {
            digits: self.digits,
            guard_digits: self.guard_digits,
            series_order: self.series_order,
            max_steps: self.max_steps,
            max_precision_attempts: 2,
            workers: 1,
            ..FlowOptions::default()
        }
    }
}

/// Which two invariants a point keeps exactly when its mass ratio is snapped to a stored
/// one (the third follows from `s + t + u = b mV^2` with the snapped `b`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SnapConvention {
    /// Keep `t` and `u`; `s` absorbs the shift (relative `1e-11` for the default
    /// masses). The small invariants of soft and collinear points stay as given.
    #[default]
    KeepTU,
    /// Keep `s` and `t`; `u` absorbs the shift `(b_snapped - b) mV^2`, the old code's
    /// convention. With the legacy parameter card, whose `mH^2 / mW^2` lies `1.5e-7`
    /// (relative) from the stored ratio, that is `2.3e-3` GeV^2, i.e. a relative change
    /// of `1e-6` of the form factors near threshold where `|u|` is a few hundred GeV^2.
    /// Use it to reproduce old numbers.
    KeepST,
}

/// Growth of the bank by the engine's own results.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct WriteBack {
    /// Only results with at least this many verified digits are stored.
    pub min_verified_digits: u32,
    /// A result is stored only if no record of its cell and mass ratio lies within this
    /// [`transport_cost`] (bounds the growth: about one record per `e^separation`
    /// factor in each singular polynomial).
    pub min_separation: f64,
}

impl Default for WriteBack {
    fn default() -> Self {
        Self {
            min_verified_digits: 18,
            min_separation: 0.05,
        }
    }
}

/// Options of [`EwEngine`].
#[derive(Clone, Debug)]
pub struct EngineOptions {
    /// Default relative tolerance on the amplitude in the helicity-summed Gram norm, used
    /// by [`crate::matrix_element::FormFactorProvider::form_factors`]. The default
    /// `1e-6` corresponds to the user's precision target of `1e-5` on the squared matrix
    /// elements with a safety factor: `|EW|^2` has twice the amplitude's relative error,
    /// and `2 Re(EW HEFT^*)` has it divided by the cosine of the angle between the two
    /// amplitudes (above 0.9 on the old Monte Carlo sample).
    pub tolerance: f64,
    /// Worker threads (1: everything on the calling thread). Clamped to 1 without a
    /// Symbolica licence.
    pub threads: usize,
    /// The production rung: double-double kernel. Its `digits` is a minimum: the digits
    /// requested for a target are `max(digits, ceil(-log10 tolerance) + kernel_margin)`
    /// over the points that need the target, capped so that `digits + guard_digits`
    /// stays within double-double (27). A tight local budget makes the kernel restart in
    /// MPFR near singular surfaces (25 to 50 times slower), so the production budget
    /// follows the tolerance instead of being fixed high.
    pub kernel: KernelSettings,
    /// Decimal digits requested from the masters beyond the tolerance: they cover the
    /// cancellation of the projection (typically 4 to 6 digits, up to 20 near
    /// threshold, where the escalation takes over).
    pub kernel_margin: u32,
    /// The escalation rung: kernel at more digits, in double-double while `digits +
    /// 6 <= 27` and in MPFR (with this rung's guard digits) beyond. Its `digits` is the
    /// most that is requested; fewer are requested when they suffice, and never more
    /// than the source holds.
    pub escalation: KernelSettings,
    /// Stored boundaries tried per target and rung before giving up on that rung.
    pub candidates: usize,
    /// Largest [`transport_cost`] of a source that is tried at all.
    pub max_cost: f64,
    /// Try records at the target's mass ratio before records at the other one.
    pub prefer_same_mass_ratio: bool,
    /// Converted boundaries kept in memory.
    pub memo_capacity: usize,
    /// Take the verified digits of a stored record as what its own per-coefficient error
    /// estimates support (`floor(-log10(largest error))`, capped by its precision) when
    /// that exceeds its claim. The converted legacy records claim 24 digits (a cap of
    /// the conversion) while their stored errors, the old code's estimates, support 25
    /// to 28; the kernel otherwise propagates a floor of `10^-24` from every source.
    pub trust_stored_errors: bool,
    /// MPFR bits of an escalated projection (doubled, up to four times this, while the
    /// projection's rounding still dominates).
    pub projection_bits: u32,
    /// Use RustFlow's checked transport as the last rung.
    pub checked_fallback: bool,
    /// Options of the checked transport (its `threads` is ignored: it runs inside the
    /// engine's task).
    pub checked: EwOptions,
    /// Insert transported vectors into the bank (off by default).
    pub write_back: Option<WriteBack>,
    /// A requested `mH^2 / mV^2` within this absolute distance of a stored ratio is
    /// replaced by the nearest one (see [`super::transport::snap_mass_ratio`]).
    pub mass_ratio_tolerance: f64,
    /// Which invariants a snapped point keeps (used by the provider when it builds
    /// points from a batch).
    pub snap_convention: SnapConvention,
    /// [`crate::matrix_element::FormFactorProvider::form_factors`] fails when a point
    /// misses the tolerance (`true`) or returns the best value (`false`).
    pub strict: bool,
}

impl Default for EngineOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            threads: 1,
            kernel: KernelSettings {
                digits: 12,
                guard_digits: 6,
                series_order: 48,
                max_steps: 300,
            },
            kernel_margin: 6,
            escalation: KernelSettings {
                digits: 30,
                guard_digits: 10,
                series_order: 64,
                max_steps: 400,
            },
            candidates: 3,
            max_cost: 14.0,
            prefer_same_mass_ratio: true,
            memo_capacity: 1024,
            trust_stored_errors: true,
            projection_bits: 128,
            checked_fallback: true,
            checked: EwOptions {
                insert_results: false,
                max_steps: 300,
                max_candidates: 2,
                ..EwOptions::default()
            },
            write_back: None,
            mass_ratio_tolerance: 1e-6,
            snap_convention: SnapConvention::KeepTU,
            strict: true,
        }
    }
}

/// How a master vector was obtained, in escalation order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Rung {
    /// The bank holds the target itself.
    Hit,
    /// Double-double kernel ([`EngineOptions::kernel`]).
    Kernel,
    /// Kernel at more digits, double-double or MPFR ([`EngineOptions::escalation`]).
    KernelEscalated,
    /// RustFlow's checked transport.
    Checked,
}

/// What happened for one of the seven master vectors of a point.
#[derive(Clone, Debug)]
pub struct KernelReport {
    /// Family of the masters.
    pub family: Family,
    /// The crossed point `(s, t, b)`.
    pub target: [Rational; 3],
    /// How the accepted values were obtained.
    pub rung: Rung,
    /// The stored point they were transported from (the target for a hit).
    pub source: [Rational; 3],
    /// Verified digits of that source.
    pub source_verified_digits: u32,
    /// The first 120 characters of the source's provenance.
    pub source_provenance: String,
    /// [`transport_cost`] between source and target.
    pub cost: f64,
    /// Whether the source has the target's mass ratio.
    pub same_mass_ratio: bool,
    /// Accepted charts (kernel) or steps (checked).
    pub steps: usize,
    /// Rejected step proposals.
    pub rejected_steps: usize,
    /// Largest Taylor order.
    pub series_order: usize,
    /// Working precision in bits.
    pub working_bits: u32,
    /// Verified digits of the result (RustFlow's scale).
    pub verified_digits: u32,
    /// Largest absolute error estimate of the result.
    pub largest_error: f64,
    /// Admissible candidates of the rung that produced the result.
    pub candidates: usize,
    /// Why candidates (of any rung) were given up, in order.
    pub rejections: Vec<String>,
    /// Whether the converted source came from the memo.
    pub memo_hit: bool,
    /// Index search.
    pub selection: StageTime,
    /// Record-to-boundary conversion (zero on a memo hit).
    pub conversion: StageTime,
    /// Transport, including failed candidates.
    pub transport: StageTime,
    /// Whether the result was inserted into the bank.
    pub inserted: bool,
    /// Why the insertion failed, if it did (the result is used regardless).
    pub write_back_error: Option<String>,
}

impl KernelReport {
    /// CPU seconds of selection, conversion and transport.
    pub fn cpu_seconds(&self) -> f64 {
        self.selection.cpu_seconds() + self.conversion.cpu_seconds() + self.transport.cpu_seconds()
    }
}

/// The form factors of one boson at one point with their error estimate.
#[derive(Clone, Debug)]
pub struct EwEstimate {
    /// The exact point evaluated.
    pub point: EwPoint,
    /// `F1..F4` rounded to binary64 (normalisation of [`crate::types`]).
    pub form_factors: FormFactors<f64>,
    /// The projection: full-precision values and the composition of the error.
    pub projection: Projected,
    /// The tolerance that was requested.
    pub tolerance: f64,
    /// Whether the estimate meets the tolerance.
    pub met: bool,
    /// The highest rung any of the seven vectors needed.
    pub rung: Rung,
    /// The seven vectors, in the order of [`NEEDED`].
    pub transports: Vec<KernelReport>,
    /// Escalation steps taken, in order.
    pub escalations: Vec<String>,
    /// All projections of this point.
    pub projection_time: StageTime,
    /// Number of projections (1 without escalation).
    pub projections: usize,
}

impl EwEstimate {
    /// Estimated relative error of the amplitude in the helicity-summed Gram norm.
    pub fn relative_error(&self) -> f64 {
        self.projection.relative_error
    }

    /// CPU seconds spent on this point (vectors shared with other points of the batch
    /// are counted for each).
    pub fn cpu_seconds(&self) -> f64 {
        self.transports
            .iter()
            .map(KernelReport::cpu_seconds)
            .sum::<f64>()
            + self.projection_time.cpu_seconds()
    }
}

/// One transport of [`EwEngine::cost_study`].
#[derive(Clone, Debug)]
pub struct CostSample {
    /// Family of the target.
    pub family: Family,
    /// Crossing index of the target (0 to 3).
    pub crossing: usize,
    /// [`transport_cost`] between source and target.
    pub cost: f64,
    /// Whether the transport succeeded.
    pub succeeded: bool,
    /// Accepted charts.
    pub steps: usize,
    /// Largest Taylor order.
    pub series_order: usize,
    /// Working precision in bits.
    pub working_bits: u32,
    /// CPU seconds of the transport.
    pub seconds: f64,
}

/// One-time costs of [`EwEngine::new`].
#[derive(Clone, Copy, Debug, Default)]
pub struct EngineLoadTimes {
    /// Loading both canonical systems and extracting their singular polynomials.
    pub systems: StageTime,
    /// Building both canonical kernels.
    pub kernels: StageTime,
    /// Building (or fetching the process-wide) compiled projection.
    pub projection: StageTime,
    /// Building the source index from the bank.
    pub index: StageTime,
}

/// How [`EwEngine::evaluate_chunk`] obtains and projects the vectors.
#[derive(Clone, Copy)]
enum Mode {
    /// Production rung, projection in double-double, escalation to the tolerance.
    Production,
    /// Fixed kernel settings and projection arithmetic, no escalation.
    Fixed(KernelSettings, Arithmetic),
}

/// A transported (or stored) master vector with its report.
#[derive(Clone)]
struct Transported {
    boundary: Arc<CachedBoundary>,
    report: KernelReport,
}

/// What is known about one target before transporting.
struct Target {
    family: Family,
    point: [Rational; 3],
    cell: Cell,
    sheets: Vec<bool>,
    z: Vec<f64>,
    germ: RootGerm,
    destination: BTreeMap<Symbol, Atom>,
}

/// The index entries of one cell.
#[derive(Default)]
struct Group {
    infos: Vec<RecordInfo>,
    /// Flat `ln |P_k|` coordinates, `stride` per entry.
    z: Vec<f64>,
    /// The coordinate with the widest spread in the cell.
    key: usize,
    /// Entry ids sorted by coordinate `key`: the search scans only the window of
    /// entries whose `key` coordinate alone does not already exceed the bound.
    order: Vec<u32>,
}

impl Group {
    /// Choose the sort coordinate and sort the entries.
    fn finalize(&mut self, stride: usize) {
        let count = self.infos.len();
        if count == 0 || stride == 0 {
            return;
        }
        let spread = |k: usize| {
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for id in 0..count {
                let x = self.z[id * stride + k];
                if x.is_finite() {
                    low = low.min(x);
                    high = high.max(x);
                }
            }
            high - low
        };
        self.key = (0..stride)
            .max_by(|&a, &b| spread(a).total_cmp(&spread(b)))
            .unwrap_or(0);
        let key = self.key;
        let z = &self.z;
        let mut order: Vec<u32> = (0..count as u32).collect();
        order.sort_by(|&a, &b| {
            z[a as usize * stride + key].total_cmp(&z[b as usize * stride + key])
        });
        self.order = order;
    }

    /// Insert the last pushed entry at its sorted position.
    fn insert_sorted(&mut self, stride: usize) {
        let id = self.infos.len() - 1;
        if self.order.len() != id {
            self.finalize(stride);
            return;
        }
        let x = self.z[id * stride + self.key];
        let key = self.key;
        let z = &self.z;
        let position = self
            .order
            .partition_point(|&other| z[other as usize * stride + key] < x);
        self.order.insert(position, id as u32);
    }
}

/// The best candidates of a search, at the target's mass ratio and at others.
struct Best {
    same: Vec<(f64, usize)>,
    other: Vec<(f64, usize)>,
    limit: usize,
    max_cost: f64,
    prefer_same: bool,
}

impl Best {
    fn bound_of(&self, list: &[(f64, usize)]) -> f64 {
        if list.len() < self.limit {
            self.max_cost
        } else {
            list.last().map_or(self.max_cost, |c| c.0)
        }
    }

    fn bound(&self, same_b: bool) -> f64 {
        if same_b || !self.prefer_same {
            self.bound_of(&self.same)
        } else {
            self.bound_of(&self.other)
        }
    }

    /// The largest bound of the two lists: no entry beyond it can enter either.
    fn window(&self) -> f64 {
        if self.prefer_same {
            self.bound_of(&self.same).max(self.bound_of(&self.other))
        } else {
            self.bound_of(&self.same)
        }
    }

    fn push(&mut self, same_b: bool, cost: f64, id: usize) {
        let limit = self.limit;
        let list = if same_b || !self.prefer_same {
            &mut self.same
        } else {
            &mut self.other
        };
        let position = list.partition_point(|c| c.0 <= cost);
        list.insert(position, (cost, id));
        list.truncate(limit);
    }
}

#[derive(Default)]
struct FamilyIndex {
    stride: usize,
    groups: HashMap<Cell, Group>,
    records: usize,
    skipped: usize,
}

struct Candidate {
    info: RecordInfo,
    cost: f64,
    same_b: bool,
}

/// Bounded map of converted boundaries.
struct Memo {
    capacity: usize,
    clock: AtomicU64,
    map: Mutex<HashMap<(Family, [u8; 16]), (Arc<CachedBoundary>, u64)>>,
    hits: AtomicU64,
    misses: AtomicU64,
}

impl Memo {
    fn new(capacity: usize) -> Self {
        Self {
            capacity,
            clock: AtomicU64::new(0),
            map: Mutex::new(HashMap::new()),
            hits: AtomicU64::new(0),
            misses: AtomicU64::new(0),
        }
    }

    fn get(&self, key: &(Family, [u8; 16])) -> Option<Arc<CachedBoundary>> {
        let tick = self.clock.fetch_add(1, Ordering::Relaxed);
        let mut map = self.map.lock().ok()?;
        let entry = map.get_mut(key)?;
        entry.1 = tick;
        self.hits.fetch_add(1, Ordering::Relaxed);
        Some(entry.0.clone())
    }

    fn insert(&self, key: (Family, [u8; 16]), boundary: Arc<CachedBoundary>) {
        self.misses.fetch_add(1, Ordering::Relaxed);
        if self.capacity == 0 {
            return;
        }
        let tick = self.clock.fetch_add(1, Ordering::Relaxed);
        if let Ok(mut map) = self.map.lock() {
            if map.len() >= self.capacity {
                // Evict the least recently used eighth at once.
                let mut ages: Vec<u64> = map.values().map(|(_, t)| *t).collect();
                ages.sort_unstable();
                let cut = ages[(ages.len() / 8).min(ages.len() - 1)];
                map.retain(|_, (_, t)| *t > cut);
            }
            map.insert(key, (boundary, tick));
        }
    }
}

/// Statistics of the boundary memo.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MemoStats {
    /// Boundaries held.
    pub held: usize,
    /// Look-ups served from the memo.
    pub hits: u64,
    /// Conversions performed.
    pub misses: u64,
}

/// The production evaluator of the electroweak form factors.
pub struct EwEngine {
    systems: [HiggsJetIntegralSystem; 2],
    singular: [SingularSet; 2],
    projection: Arc<Projection>,
    bank: Arc<PointBank>,
    index: RwLock<[FamilyIndex; 2]>,
    memo: Memo,
    options: EngineOptions,
    threads: usize,
    pool: Option<rayon::ThreadPool>,
    checked: OnceLock<std::result::Result<EwEvaluator, String>>,
    warnings: Vec<String>,
    load: EngineLoadTimes,
}

impl std::fmt::Debug for EwEngine {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EwEngine")
            .field("threads", &self.threads)
            .field("options", &self.options)
            .field("warnings", &self.warnings)
            .finish()
    }
}

fn family_slot(family: Family) -> usize {
    match family {
        Family::Planar => 0,
        Family::Nonplanar => 1,
    }
}

fn short(text: &str, limit: usize) -> String {
    if text.len() <= limit {
        text.to_owned()
    } else {
        let mut end = limit;
        while !text.is_char_boundary(end) {
            end -= 1;
        }
        format!("{}...", &text[..end])
    }
}

fn approximate(point: &[Rational; 3]) -> String {
    format!(
        "({:.6e}, {:.6e}, {:.6e})",
        point[0].to_f64(),
        point[1].to_f64(),
        point[2].to_f64()
    )
}

fn largest_error(boundary: &CachedBoundary) -> f64 {
    boundary
        .accuracy
        .comparison_errors()
        .iter()
        .flatten()
        .map(|e| e.to_f64())
        .fold(0.0, f64::max)
}

impl EwEngine {
    /// Load the systems, build the kernels, the projection and the source index of
    /// `bank`.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for inconsistent options, [`Error::RustFlow`] or
    /// [`Error::Unsupported`] when a system, a kernel or the projection cannot be built.
    pub fn new(bank: Arc<PointBank>, options: EngineOptions) -> Result<Self> {
        if !(options.tolerance > 0.0)
            || options.candidates == 0
            || options.threads == 0
            || !(options.max_cost > 0.0)
            || options.projection_bits < 107
        {
            return Err(Error::InvalidInput(
                "tolerance, candidates, threads and max_cost must be positive and \
                 projection_bits above 106"
                    .into(),
            ));
        }
        if options.kernel.digits + options.kernel.guard_digits > 27 {
            return Err(Error::InvalidInput(
                "the production kernel rung must fit double-double arithmetic \
                 (digits + guard_digits <= 27)"
                    .into(),
            ));
        }
        super::transport::snap_mass_ratio(&Rational::from(2), options.mass_ratio_tolerance)?;
        options.kernel.flow_options().validate()?;
        options.escalation.flow_options().validate()?;
        crate::data::install();
        let mut load = EngineLoadTimes::default();
        let watch = Stopwatch::start();
        let planar = HiggsJetIntegralSystem::load(plugin_kind(Family::Planar), NAMESPACE)?;
        let nonplanar = HiggsJetIntegralSystem::load(plugin_kind(Family::Nonplanar), NAMESPACE)?;
        let singular = [
            SingularSet::of_system(&planar)?,
            SingularSet::of_system(&nonplanar)?,
        ];
        load.systems = watch.stop();
        let watch = Stopwatch::start();
        planar.canonical_system().kernel()?;
        nonplanar.canonical_system().kernel()?;
        load.kernels = watch.stop();
        let watch = Stopwatch::start();
        let projection = Projection::shared()?;
        load.projection = watch.stop();
        let mut warnings = Vec::new();
        let mut threads = options.threads;
        if threads > 1 && !LicenseManager::is_licensed() {
            let warning = format!(
                "Symbolica is not licensed: the electroweak engine runs on one thread instead \
                 of {threads} (an unlicensed Symbolica aborts the process when a second thread \
                 uses it)"
            );
            eprintln!("pp_hj: {warning}");
            warnings.push(warning);
            threads = 1;
        }
        let pool = if threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .thread_name(|index| format!("pp_hj-ew-{index}"))
                    .build()
                    .map_err(|e| Error::InvalidInput(format!("worker pool: {e}")))?,
            )
        } else {
            None
        };
        let engine = Self {
            systems: [planar, nonplanar],
            singular,
            projection,
            memo: Memo::new(options.memo_capacity),
            bank,
            index: RwLock::new([FamilyIndex::default(), FamilyIndex::default()]),
            options,
            threads,
            pool,
            checked: OnceLock::new(),
            warnings,
            load,
        };
        let watch = Stopwatch::start();
        engine.rebuild_index()?;
        let mut engine = engine;
        engine.load.index = watch.stop();
        Ok(engine)
    }

    /// Rebuild the source index from the bank, e.g. after records were added to it by
    /// other code. Records on a singular surface or not on their physical root sheets
    /// are skipped (counted in [`EwEngine::index_counts`]).
    ///
    /// # Errors
    /// Never at present; kept fallible for banks that fail to enumerate.
    pub fn rebuild_index(&self) -> Result<()> {
        let mut fresh = [FamilyIndex::default(), FamilyIndex::default()];
        for family in [Family::Planar, Family::Nonplanar] {
            let index = &mut fresh[family_slot(family)];
            index.stride = self.singular(family).len();
            for info in self.bank.infos(family) {
                self.add_to_index(index, info, false);
            }
            let stride = index.stride;
            for group in index.groups.values_mut() {
                group.finalize(stride);
            }
        }
        *self
            .index
            .write()
            .map_err(|_| Error::InvalidInput("source index lock poisoned".into()))? = fresh;
        Ok(())
    }

    fn add_to_index(&self, index: &mut FamilyIndex, info: RecordInfo, keep_sorted: bool) {
        let set = self.singular(info.family);
        let admissible = set.cell(&info.point).ok().filter(|_| {
            physical_root_sheets(info.family, &info.point)
                .is_ok_and(|sheets| sheets == info.root_sheets)
        });
        let stride = index.stride;
        match admissible {
            Some(cell) => {
                let group = index.groups.entry(cell).or_default();
                group.z.extend(set.log_coordinates(&info.point));
                group.infos.push(info);
                if keep_sorted {
                    group.insert_sorted(stride);
                }
                index.records += 1;
            }
            None => index.skipped += 1,
        }
    }

    /// Records indexed and records skipped (singular point or non-physical sheets), per
    /// family `[planar, non-planar]`.
    pub fn index_counts(&self) -> [(usize, usize); 2] {
        match self.index.read() {
            Ok(index) => [
                (index[0].records, index[0].skipped),
                (index[1].records, index[1].skipped),
            ],
            Err(_) => [(0, 0); 2],
        }
    }

    /// The options.
    pub fn options(&self) -> &EngineOptions {
        &self.options
    }

    /// Worker threads actually used (after the licence clamp).
    pub fn threads(&self) -> usize {
        self.threads
    }

    /// Warnings raised at construction (e.g. the thread clamp without a licence).
    pub fn warnings(&self) -> &[String] {
        &self.warnings
    }

    /// One-time costs of the construction.
    pub fn load_times(&self) -> EngineLoadTimes {
        self.load
    }

    /// The bank the engine draws from (and writes to, with [`EngineOptions::write_back`]).
    pub fn bank(&self) -> &Arc<PointBank> {
        &self.bank
    }

    /// The compiled projection.
    pub fn projection(&self) -> &Arc<Projection> {
        &self.projection
    }

    /// The canonical system of `family`.
    pub fn system(&self, family: Family) -> &HiggsJetIntegralSystem {
        &self.systems[family_slot(family)]
    }

    /// The singular polynomials of `family`.
    pub fn singular(&self, family: Family) -> &SingularSet {
        &self.singular[family_slot(family)]
    }

    /// Statistics of the boundary memo.
    pub fn memo_stats(&self) -> MemoStats {
        MemoStats {
            held: self.memo.map.lock().map(|m| m.len()).unwrap_or(0),
            hits: self.memo.hits.load(Ordering::Relaxed),
            misses: self.memo.misses.load(Ordering::Relaxed),
        }
    }

    fn target(&self, family: Family, point: &[Rational; 3]) -> Result<Target> {
        let set = self.singular(family);
        let cell = set.cell(point)?;
        let sheets = physical_root_sheets(family, point)?;
        let system = self.system(family);
        Ok(Target {
            family,
            point: point.clone(),
            cell,
            z: set.log_coordinates(point),
            germ: root_germ(system, &sheets)?,
            sheets,
            destination: coordinates(system, point),
        })
    }

    /// Admissible stored boundaries for `target` with at least `digits` verified digits,
    /// best first, and the exact hit if the bank holds the target.
    fn candidates(
        &self,
        target: &Target,
        digits: u32,
        limit: usize,
    ) -> Result<(Vec<Candidate>, Option<RecordInfo>, usize)> {
        let index = self
            .index
            .read()
            .map_err(|_| Error::InvalidInput("source index lock poisoned".into()))?;
        let family = &index[family_slot(target.family)];
        let Some(group) = family.groups.get(&target.cell) else {
            return Ok((Vec::new(), None, 0));
        };
        let stride = family.stride;
        let b = &target.point[2];
        let b64 = b.to_f64();
        let mut best = Best {
            same: Vec::new(),
            other: Vec::new(),
            limit,
            max_cost: self.options.max_cost,
            prefer_same: self.options.prefer_same_mass_ratio,
        };
        let mut hit = None;
        let key = group.key;
        let anchor = target.z[key];
        let coordinate = |id: usize| group.z[id * stride + key];
        let mut visit = |id: usize, best: &mut Best| {
            let info = &group.infos[id];
            if self.effective_digits(info) < digits || info.root_sheets != target.sheets {
                return;
            }
            let same_b = info.point[2].to_f64() == b64 && info.point[2] == *b;
            let z = &group.z[id * stride..(id + 1) * stride];
            let bound = best.bound(same_b);
            let cost = transport_cost_bounded(&target.z, z, bound);
            if cost == 0.0 && info.point == target.point {
                hit = Some(info.clone());
                return;
            }
            if cost <= bound {
                best.push(same_b, cost, id);
            }
        };
        // Scan outwards from the target's position in the sort order; the key
        // coordinate alone is a lower bound of the cost.
        let start = group
            .order
            .partition_point(|&id| coordinate(id as usize) < anchor);
        for &id in &group.order[start..] {
            if coordinate(id as usize) - anchor > best.window() {
                break;
            }
            visit(id as usize, &mut best);
        }
        for &id in group.order[..start].iter().rev() {
            if anchor - coordinate(id as usize) > best.window() {
                break;
            }
            visit(id as usize, &mut best);
        }
        let candidates: Vec<Candidate> = best
            .same
            .into_iter()
            .chain(best.other)
            .map(|(cost, id)| Candidate {
                same_b: group.infos[id].point[2] == *b,
                info: group.infos[id].clone(),
                cost,
            })
            .collect();
        // The number of admissible records is reported only when nothing was found.
        let admissible = if candidates.is_empty() {
            group
                .infos
                .iter()
                .filter(|info| {
                    self.effective_digits(info) >= digits && info.root_sheets == target.sheets
                })
                .count()
        } else {
            candidates.len()
        };
        Ok((candidates, hit, admissible))
    }

    /// Verified digits of a stored record as the engine uses them: its claim, or with
    /// [`EngineOptions::trust_stored_errors`] what its largest stored error supports on
    /// RustFlow's scale `max(1, |value|)` when that is more, capped by its precision.
    pub fn effective_digits(&self, info: &RecordInfo) -> u32 {
        if !self.options.trust_stored_errors {
            return info.verified_digits;
        }
        let cap = ((f64::from(info.bits) * std::f64::consts::LOG10_2) as u32).saturating_sub(4);
        let supported = if info.max_error > 0.0 {
            (-info.max_error.log10()).floor().clamp(0.0, 1e6) as u32
        } else {
            cap
        };
        info.verified_digits.max(supported.min(cap))
    }

    fn convert(&self, info: &RecordInfo) -> Result<(Arc<CachedBoundary>, bool, StageTime)> {
        let watch = Stopwatch::start();
        let key = (info.family, info.digest);
        if let Some(boundary) = self.memo.get(&key) {
            return Ok((boundary, true, watch.stop()));
        }
        let record = self.bank.record(info)?.ok_or_else(|| {
            Error::Cache(format!(
                "the record at {} is no longer in the bank",
                approximate(&info.point)
            ))
        })?;
        // Indexed records are regular points of their cell on the physical sheets, and
        // the kernel tests the ends of every segment exactly: RustFlow's exact domain
        // test of the source is not repeated here.
        let digits = self.effective_digits(info);
        let boundary = if digits > record.verified_digits {
            let mut trusted = (*record).clone();
            trusted.verified_digits = digits;
            cached_boundary_unchecked(self.system(info.family), &trusted)?
        } else {
            cached_boundary_unchecked(self.system(info.family), &record)?
        };
        let boundary = Arc::new(boundary);
        self.memo.insert(key, boundary.clone());
        Ok((boundary, false, watch.stop()))
    }

    fn empty_report(&self, target: &Target, rung: Rung) -> KernelReport {
        KernelReport {
            family: target.family,
            target: target.point.clone(),
            rung,
            source: target.point.clone(),
            source_verified_digits: 0,
            source_provenance: String::new(),
            cost: 0.0,
            same_mass_ratio: true,
            steps: 0,
            rejected_steps: 0,
            series_order: 0,
            working_bits: 0,
            verified_digits: 0,
            largest_error: 0.0,
            candidates: 0,
            rejections: Vec::new(),
            memo_hit: false,
            selection: StageTime::default(),
            conversion: StageTime::default(),
            transport: StageTime::default(),
            inserted: false,
            write_back_error: None,
        }
    }

    /// Transport `target` with the kernel at `settings`, trying the best candidates
    /// with at least `source_digits` verified digits.
    fn kernel_transport(
        &self,
        target: &Target,
        rung: Rung,
        settings: &KernelSettings,
        source_digits: u32,
        history: &mut Vec<String>,
    ) -> Result<Transported> {
        let mut report = self.empty_report(target, rung);
        let watch = Stopwatch::start();
        let (candidates, hit, admissible) =
            self.candidates(target, source_digits, self.options.candidates)?;
        report.selection = watch.stop();
        report.candidates = candidates.len();
        if let Some(info) = hit {
            match self.convert(&info) {
                Ok((boundary, memo_hit, conversion)) => {
                    report.rung = Rung::Hit;
                    report.memo_hit = memo_hit;
                    report.conversion = conversion;
                    report.source_verified_digits = boundary.accuracy.verified_digits();
                    report.source_provenance = short(&info.provenance, 120);
                    report.verified_digits = boundary.accuracy.verified_digits();
                    report.largest_error = largest_error(&boundary);
                    report.rejections = std::mem::take(history);
                    return Ok(Transported { boundary, report });
                }
                Err(error) => history.push(format!("stored record at the target: {error}")),
            }
        }
        if candidates.is_empty() {
            let reason = format!(
                "{rung:?}: no stored boundary of cell {} with {} or more verified digits within \
                 cost {} of the target ({admissible} admissible record(s) in the cell)",
                target.cell, source_digits, self.options.max_cost
            );
            history.push(reason);
            return Err(Error::Cache(format!(
                "no stored boundary can serve (s, t, b) = {} of the {:?} family: {}",
                approximate(&target.point),
                target.family,
                history.join("; ")
            )));
        }
        let flow = settings.flow_options();
        let range = EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?;
        let context = RunContext::default();
        let system = self.system(target.family);
        let mut transport_time = StageTime::default();
        let mut conversion_time = StageTime::default();
        for candidate in &candidates {
            let label = approximate(&candidate.info.point);
            let (source, memo_hit, conversion) = match self.convert(&candidate.info) {
                Ok(converted) => converted,
                Err(error) => {
                    history.push(format!("{rung:?} source {label}: unusable record: {error}"));
                    continue;
                }
            };
            conversion_time = conversion_time.plus(conversion);
            let watch = Stopwatch::start();
            let outcome = system.transport().transport_from(
                &source,
                &target.destination,
                Some(&target.germ),
                range,
                &flow,
                &context,
            );
            transport_time = transport_time.plus(watch.stop());
            match outcome {
                Ok(result) => {
                    let boundary = Arc::new(result.boundary);
                    if let Some(diagnostics) = &result.diagnostics {
                        report.steps = diagnostics.steps;
                        report.rejected_steps = diagnostics.rejected_steps;
                        report.series_order = diagnostics.series_order;
                        report.working_bits = diagnostics.working_bits;
                    }
                    report.source = candidate.info.point.clone();
                    report.source_verified_digits = source.accuracy.verified_digits();
                    report.source_provenance = short(&candidate.info.provenance, 120);
                    report.cost = candidate.cost;
                    report.same_mass_ratio = candidate.same_b;
                    report.memo_hit = memo_hit;
                    report.verified_digits = boundary.accuracy.verified_digits();
                    report.largest_error = largest_error(&boundary);
                    report.conversion = conversion_time;
                    report.transport = transport_time;
                    report.rejections = std::mem::take(history);
                    let mut transported = Transported { boundary, report };
                    self.write_back(target, &mut transported);
                    return Ok(transported);
                }
                Err(error) => {
                    use symbolica_amflow::Error as Flow;
                    let recoverable = matches!(
                        error,
                        Flow::Unsupported(_)
                            | Flow::Accuracy(_)
                            | Flow::Limit(_)
                            | Flow::Numerical(_)
                            | Flow::InsufficientPrecision { .. }
                            | Flow::InvalidInput(_)
                    );
                    history.push(format!(
                        "{rung:?} source {label} (cost {:.3}): {error}",
                        candidate.cost
                    ));
                    if !recoverable {
                        return Err(error.into());
                    }
                }
            }
        }
        Err(Error::Cache(format!(
            "no stored boundary could be transported to (s, t, b) = {} of the {:?} family: {}",
            approximate(&target.point),
            target.family,
            history.join("; ")
        )))
    }

    fn checked_evaluator(&self) -> Result<&EwEvaluator> {
        self.checked
            .get_or_init(|| {
                let source: Arc<dyn BoundarySource> = self.bank.clone();
                EwEvaluator::new(
                    source,
                    EwOptions {
                        threads: 1,
                        insert_results: false,
                        insert_checkpoints: false,
                        ..self.options.checked.clone()
                    },
                )
                .map_err(|e| e.to_string())
            })
            .as_ref()
            .map_err(|message| Error::Unsupported(format!("checked transport: {message}")))
    }

    /// RustFlow's checked transport at `digits`.
    fn checked_transport(
        &self,
        target: &Target,
        digits: u32,
        history: &mut Vec<String>,
    ) -> Result<Transported> {
        let evaluator = self.checked_evaluator()?;
        let mut report = self.empty_report(target, Rung::Checked);
        let watch = Stopwatch::start();
        let outcome = evaluator.masters_at(target.family, &target.point, digits);
        report.transport = watch.stop();
        let masters = outcome.inspect_err(|error| {
            history.push(format!("Checked at {digits} digits: {error}"));
        })?;
        let watch = Stopwatch::start();
        let boundary = Arc::new(cached_boundary(
            self.system(target.family),
            &masters.record,
        )?);
        report.conversion = watch.stop();
        report.source = masters.report.source.clone();
        report.source_verified_digits = masters.report.source_verified_digits;
        report.steps = masters.report.steps;
        report.rejected_steps = masters.report.rejected_steps;
        report.series_order = masters.report.expansion_order;
        report.working_bits = masters.report.working_bits;
        report.verified_digits = boundary.accuracy.verified_digits();
        report.largest_error = largest_error(&boundary);
        report.candidates = masters.report.candidates;
        history.extend(masters.report.rejections.iter().cloned());
        report.rejections = std::mem::take(history);
        let mut transported = Transported { boundary, report };
        self.write_back(target, &mut transported);
        Ok(transported)
    }

    /// Insert a transported vector into the bank when [`EngineOptions::write_back`] asks
    /// for it and no record of its cell and mass ratio is nearer than the separation.
    fn write_back(&self, target: &Target, transported: &mut Transported) {
        let Some(policy) = self.options.write_back else {
            return;
        };
        if transported.report.rung == Rung::Hit
            || transported.boundary.accuracy.verified_digits() < policy.min_verified_digits
        {
            return;
        }
        // Separation from the stored records (all digits, same mass ratio).
        match self.candidates(target, 0, 1) {
            Ok((nearest, hit, _)) => {
                if hit.is_some()
                    || nearest
                        .first()
                        .is_some_and(|c| c.same_b && c.cost < policy.min_separation)
                {
                    return;
                }
            }
            Err(error) => {
                transported.report.write_back_error = Some(error.to_string());
                return;
            }
        }
        let system = self.system(target.family);
        let outcome = boundary_record(system, &transported.boundary).and_then(|mut record| {
            let evidence = match transported.report.rung {
                Rung::Checked => "verified by RustFlow's checked recomputation",
                _ => "estimated by RustFlow's canonical kernel (single pass)",
            };
            record.provenance = format!(
                "pp_hj {:?} transport, error {evidence}, from (s, t, b) = {} [{}]",
                transported.report.rung,
                approximate(&transported.report.source),
                short(&transported.report.source_provenance, 60)
            );
            self.bank.insert_record(&record)
        });
        match outcome {
            Ok(crate::cache::InsertOutcome::Kept) => {}
            Ok(_) => {
                transported.report.inserted = true;
                let info = self
                    .bank
                    .nearest_info(
                        target.family,
                        &target.point,
                        &crate::cache::Query {
                            limit: 1,
                            min_verified_digits: 0,
                            root_sheets: Some(target.sheets.clone()),
                            same_b: true,
                        },
                    )
                    .into_iter()
                    .map(|(_, info)| info)
                    .find(|info| info.point == target.point);
                match (info, self.index.write()) {
                    (Some(info), Ok(mut index)) => {
                        let slot = family_slot(target.family);
                        self.add_to_index(&mut index[slot], info, true);
                    }
                    _ => {
                        transported.report.write_back_error =
                            Some("inserted record could not be indexed".into());
                    }
                }
            }
            Err(error) => transported.report.write_back_error = Some(error.to_string()),
        }
    }

    /// Digits requested from the production rung for points with `tolerance`.
    pub fn production_digits(&self, tolerance: f64) -> u32 {
        let kernel = self.options.kernel;
        let wanted = (-tolerance.log10()).ceil().max(0.0) as u32 + self.options.kernel_margin;
        wanted
            .max(kernel.digits)
            .min(DOUBLE_DOUBLE_DIGITS.saturating_sub(kernel.guard_digits))
    }

    /// The vector for `target` at the production rung (digits from the tightest
    /// tolerance of the points that need it), falling back to the higher rungs when it
    /// fails.
    fn obtain(&self, target: &Target, tolerance: f64) -> Result<Transported> {
        let mut history = Vec::new();
        let kernel = KernelSettings {
            digits: self.production_digits(tolerance),
            ..self.options.kernel
        };
        match self.kernel_transport(target, Rung::Kernel, &kernel, kernel.digits, &mut history) {
            Ok(result) => Ok(result),
            Err(error) => self
                .escalate(target, kernel.digits + 2, &mut history)
                .map_err(|_| error_with_history(error, &history)),
        }
    }

    /// The vector for `target` at a rung above the production one, with `digits` digits
    /// requested: the kernel at those digits (double-double while they fit, MPFR
    /// beyond), then the checked transport.
    fn escalate(
        &self,
        target: &Target,
        digits: u32,
        history: &mut Vec<String>,
    ) -> Result<Transported> {
        let digits = digits
            .min(self.options.escalation.digits)
            .max(self.options.kernel.digits);
        let guard = self.options.kernel.guard_digits;
        let settings = if digits + guard <= DOUBLE_DOUBLE_DIGITS {
            KernelSettings {
                digits,
                guard_digits: guard,
                ..self.options.escalation
            }
        } else {
            KernelSettings {
                digits,
                ..self.options.escalation
            }
        };
        // Sources need one digit more than requested (their own floor is propagated).
        match self.kernel_transport(
            target,
            Rung::KernelEscalated,
            &settings,
            digits + 1,
            history,
        ) {
            Ok(result) => Ok(result),
            Err(error) => {
                if self.options.checked_fallback {
                    self.checked_transport(target, digits.max(16), history)
                } else {
                    Err(error)
                }
            }
        }
    }

    /// Transport each of the seven targets of `point` from each of its
    /// [`EngineOptions::candidates`] best sources (not only until the first success) at
    /// `kernel`, on the calling thread, to relate the selection metric to the kernel's
    /// actual cost. Nothing is stored.
    ///
    /// # Errors
    /// As [`EwEngine::evaluate`] for the targets.
    pub fn cost_study(&self, point: &EwPoint, kernel: KernelSettings) -> Result<Vec<CostSample>> {
        let flow = kernel.flow_options();
        let range = EpsilonRange::new(0, EPSILON_ORDERS as i32 - 1)?;
        let context = RunContext::default();
        let crossed = point.crossings();
        let mut samples = Vec::new();
        for (family, crossing) in NEEDED {
            let target = self.target(family, &crossed[crossing])?;
            let (candidates, _, _) =
                self.candidates(&target, kernel.digits, self.options.candidates)?;
            for candidate in candidates {
                let (source, _, _) = self.convert(&candidate.info)?;
                let watch = Stopwatch::start();
                let outcome = self.system(family).transport().transport_from(
                    &source,
                    &target.destination,
                    Some(&target.germ),
                    range,
                    &flow,
                    &context,
                );
                let seconds = watch.stop().cpu_seconds();
                let diagnostics = outcome.as_ref().ok().and_then(|r| r.diagnostics.clone());
                samples.push(CostSample {
                    family,
                    crossing,
                    cost: candidate.cost,
                    succeeded: outcome.is_ok(),
                    steps: diagnostics.as_ref().map_or(0, |d| d.steps),
                    series_order: diagnostics.as_ref().map_or(0, |d| d.series_order),
                    working_bits: diagnostics.as_ref().map_or(0, |d| d.working_bits),
                    seconds,
                });
            }
        }
        Ok(samples)
    }

    fn run<T: Sync, R: Send>(&self, items: &[T], task: impl Fn(&T) -> R + Sync + Send) -> Vec<R> {
        match &self.pool {
            Some(pool) if items.len() > 1 => {
                pool.install(|| items.par_iter().with_max_len(1).map(&task).collect())
            }
            _ => items.iter().map(task).collect(),
        }
    }

    /// The form factors at many points, one result per point, each meeting its
    /// tolerance when the escalation ladder allows. Identical master vectors of
    /// different points are transported once.
    ///
    /// # Errors
    /// Per point: [`Error::InvalidInput`] for a tolerance that is not positive,
    /// [`Error::Kinematics`] for a point on a singular surface, [`Error::Cache`] when no
    /// stored boundary can serve one of its vectors at any rung. The outer result fails
    /// only when the number of tolerances differs from the number of points.
    pub fn evaluate(
        &self,
        points: &[EwPoint],
        tolerances: &[f64],
    ) -> Result<Vec<Result<EwEstimate>>> {
        if tolerances.len() != points.len() {
            return Err(Error::InvalidInput(format!(
                "{} tolerances for {} points",
                tolerances.len(),
                points.len()
            )));
        }
        // Transported vectors are held until their points are projected (about 50 kB
        // each, 7 per point): work through the batch in chunks that keep every thread
        // busy without holding the whole batch.
        let chunk = (CHUNK_PER_THREAD * self.threads).max(MIN_CHUNK);
        let mut results = Vec::with_capacity(points.len());
        for (points, tolerances) in points.chunks(chunk).zip(tolerances.chunks(chunk)) {
            results.extend(self.evaluate_chunk(points, tolerances, Mode::Production));
            super::timing::release_free_memory();
        }
        Ok(results)
    }

    /// The form factors with every vector transported at the given kernel settings
    /// (double-double when `digits + guard_digits <= 27`, MPFR beyond; sources need
    /// `kernel.digits` verified digits) and one projection in `arithmetic`, without
    /// escalation; for reference evaluations and calibration. The estimates' tolerance
    /// is infinite.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for invalid settings; per point as
    /// [`EwEngine::evaluate`], without the higher rungs.
    pub fn evaluate_fixed(
        &self,
        points: &[EwPoint],
        kernel: KernelSettings,
        arithmetic: Arithmetic,
    ) -> Result<Vec<Result<EwEstimate>>> {
        kernel.flow_options().validate()?;
        let tolerances = vec![f64::INFINITY; points.len()];
        let chunk = (CHUNK_PER_THREAD * self.threads).max(MIN_CHUNK);
        let mut results = Vec::with_capacity(points.len());
        for (points, tolerances) in points.chunks(chunk).zip(tolerances.chunks(chunk)) {
            results.extend(self.evaluate_chunk(
                points,
                tolerances,
                Mode::Fixed(kernel, arithmetic),
            ));
        }
        Ok(results)
    }

    fn evaluate_chunk(
        &self,
        points: &[EwPoint],
        tolerances: &[f64],
        mode: Mode,
    ) -> Vec<Result<EwEstimate>> {
        // Unique targets.
        let mut keys: HashMap<(Family, [Rational; 3]), usize> = HashMap::new();
        let mut unique: Vec<(Family, [Rational; 3])> = Vec::new();
        let mut wiring: Vec<[usize; SLOTS]> = Vec::with_capacity(points.len());
        for point in points {
            let crossed = point.crossings();
            wiring.push(NEEDED.map(|(family, crossing)| {
                let key = (family, crossed[crossing].clone());
                *keys.entry(key.clone()).or_insert_with(|| {
                    unique.push(key);
                    unique.len() - 1
                })
            }));
        }
        let targets: Vec<Result<Target>> = unique
            .iter()
            .map(|(family, point)| self.target(*family, point))
            .collect();
        // The tightest tolerance of the points that share a target.
        let mut target_tolerance = vec![f64::INFINITY; unique.len()];
        for (wires, &tolerance) in wiring.iter().zip(tolerances) {
            for &t in wires {
                if tolerance > 0.0 {
                    target_tolerance[t] = target_tolerance[t].min(tolerance);
                }
            }
        }
        // Production rung for every target, non-planar first (longer).
        let mut order: Vec<usize> = (0..unique.len()).filter(|&t| targets[t].is_ok()).collect();
        order.sort_by_key(|&t| (unique[t].0 == Family::Planar, t));
        let computed = self.run(&order, |&t| match (&targets[t], mode) {
            (Ok(target), Mode::Production) => self.obtain(target, target_tolerance[t].min(1.0)),
            (Ok(target), Mode::Fixed(kernel, _)) => {
                let mut history = Vec::new();
                self.kernel_transport(target, Rung::Kernel, &kernel, kernel.digits, &mut history)
            }
            (Err(error), _) => Err(duplicate(error)),
        });
        let mut first: Vec<Option<Result<Transported>>> = (0..unique.len()).map(|_| None).collect();
        for (t, result) in order.into_iter().zip(computed) {
            first[t] = Some(result);
        }
        let jobs: Vec<usize> = (0..points.len()).collect();
        self.run(&jobs, |&p| {
            if !(tolerances[p] > 0.0) {
                return Err(Error::InvalidInput(format!(
                    "the tolerance must be positive, got {}",
                    tolerances[p]
                )));
            }
            let mut slots = Vec::with_capacity(SLOTS);
            for &t in &wiring[p] {
                match (&targets[t], &first[t]) {
                    (Err(error), _) => return Err(duplicate(error)),
                    (Ok(_), Some(Ok(transported))) => slots.push(transported.clone()),
                    (Ok(_), Some(Err(error))) => return Err(duplicate(error)),
                    (Ok(_), None) => {
                        return Err(Error::InvalidInput(
                            "a planned transport was not run".into(),
                        ));
                    }
                }
            }
            let targets: Vec<&Target> = wiring[p]
                .iter()
                .map(|&t| targets[t].as_ref().expect("checked above"))
                .collect();
            match mode {
                Mode::Production => self.finish(&points[p], tolerances[p], &targets, slots),
                Mode::Fixed(_, arithmetic) => {
                    let watch = Stopwatch::start();
                    let projected = self.project(&points[p], &slots, arithmetic)?;
                    Ok(self.estimate(
                        &points[p],
                        f64::INFINITY,
                        slots,
                        projected,
                        Vec::new(),
                        watch.stop(),
                        1,
                    ))
                }
            }
        })
    }

    fn project(
        &self,
        point: &EwPoint,
        slots: &[Transported],
        arithmetic: Arithmetic,
    ) -> Result<Projected> {
        let masters: [MasterValues<'_>; SLOTS] = std::array::from_fn(|slot| MasterValues {
            coefficients: &slots[slot].boundary.coefficients,
            errors: slots[slot].boundary.accuracy.comparison_errors(),
        });
        self.projection
            .evaluate(point.point(), point.mv2(), &masters, arithmetic)
    }

    /// Project and escalate until the tolerance is met or the ladder ends.
    fn finish(
        &self,
        point: &EwPoint,
        tolerance: f64,
        targets: &[&Target],
        mut slots: Vec<Transported>,
    ) -> Result<EwEstimate> {
        let mut escalations = Vec::new();
        let mut arithmetic = Arithmetic::Double;
        let mut projection_time = StageTime::default();
        let mut projections = 0usize;
        let mut exhausted = [false; SLOTS];
        let projected = loop {
            let watch = Stopwatch::start();
            let projected = self.project(point, &slots, arithmetic)?;
            projection_time = projection_time.plus(watch.stop());
            projections += 1;
            if projected.relative_error <= tolerance {
                break projected;
            }
            if projected.rounding_relative_error > tolerance / 2.0 || projected.ill_conditioned {
                let bits = match arithmetic {
                    Arithmetic::Double => Some(self.options.projection_bits),
                    Arithmetic::Multiple(bits) if bits < 4 * self.options.projection_bits => {
                        Some(2 * bits)
                    }
                    Arithmetic::Multiple(_) => None,
                };
                if let Some(bits) = bits {
                    escalations.push(format!(
                        "projection rounding {:.2e} (relative): MPFR projection at {bits} bits",
                        projected.rounding_relative_error
                    ));
                    arithmetic = Arithmetic::Multiple(bits);
                    continue;
                }
            }
            if projected.master_relative_error <= tolerance / 2.0 {
                break projected;
            }
            // Escalate the vector with the largest contribution that can still escalate.
            let candidate = (0..SLOTS)
                .filter(|&slot| !exhausted[slot] && slots[slot].report.rung != Rung::Checked)
                .max_by(|&a, &b| {
                    projected.slot_relative_errors[a].total_cmp(&projected.slot_relative_errors[b])
                });
            let Some(slot) = candidate else {
                break projected;
            };
            let current = &slots[slot].report;
            let factor = projected.slot_relative_errors[slot] / (tolerance / (2.0 * SLOTS as f64));
            let digits = (current.verified_digits + factor.max(1.0).log10().ceil() as u32 + 1)
                .clamp(
                    self.options.kernel.digits + 1,
                    self.options.escalation.digits,
                );
            let mut history = Vec::new();
            let outcome = match current.rung {
                Rung::Hit | Rung::Kernel => self.escalate(targets[slot], digits, &mut history),
                Rung::KernelEscalated if self.options.checked_fallback => {
                    self.checked_transport(targets[slot], digits.max(16), &mut history)
                }
                _ => Err(Error::Cache("no further rung".into())),
            };
            match outcome {
                Ok(better) => {
                    escalations.push(format!(
                        "vector {slot} ({:?}): relative contribution {:.2e}, {:?} at {} digits -> {:?} with {} digits",
                        targets[slot].family,
                        projected.slot_relative_errors[slot],
                        current.rung,
                        current.verified_digits,
                        better.report.rung,
                        better.report.verified_digits
                    ));
                    // Keep the more accurate of the two.
                    if better.report.largest_error < slots[slot].report.largest_error {
                        slots[slot] = better;
                    } else {
                        exhausted[slot] = true;
                    }
                }
                Err(error) => {
                    escalations.push(format!(
                        "vector {slot}: escalation failed: {}",
                        short(&error.to_string(), 300)
                    ));
                    exhausted[slot] = true;
                }
            }
        };
        Ok(self.estimate(
            point,
            tolerance,
            slots,
            projected,
            escalations,
            projection_time,
            projections,
        ))
    }

    #[allow(clippy::too_many_arguments)]
    fn estimate(
        &self,
        point: &EwPoint,
        tolerance: f64,
        slots: Vec<Transported>,
        projected: Projected,
        escalations: Vec<String>,
        projection_time: StageTime,
        projections: usize,
    ) -> EwEstimate {
        let rung = slots
            .iter()
            .map(|s| s.report.rung)
            .max()
            .unwrap_or(Rung::Hit);
        let form_factors = FormFactors {
            values: std::array::from_fn(|i| {
                symbolica::domains::float::Complex::new(
                    projected.values[i].re.to_f64(),
                    projected.values[i].im.to_f64(),
                )
            }),
        };
        EwEstimate {
            point: point.clone(),
            form_factors,
            met: projected.relative_error <= tolerance,
            tolerance,
            rung,
            transports: slots.into_iter().map(|s| s.report).collect(),
            escalations,
            projection_time,
            projections,
            projection: projected,
        }
    }
}

fn error_with_history(error: Error, history: &[String]) -> Error {
    match error {
        Error::Cache(_) => Error::Cache(history.join("; ")),
        other => other,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The windowed search returns exactly the candidates of an exhaustive scan.
    #[test]
    fn windowed_search_equals_exhaustive_search() {
        let bank = PointBank::new();
        bank.load_dir(crate::cache::default_bank_dir()).unwrap();
        let engine = EwEngine::new(
            Arc::new(bank),
            EngineOptions {
                candidates: 4,
                ..EngineOptions::default()
            },
        )
        .unwrap();
        let mh2 = 125.09f64 * 125.09;
        let mut compared = 0;
        for (s, t) in [
            (1.0e6, -3.0e5),
            (2.0e4, -1.0e2),
            (1.6e7, -5.0e3),
            (4.0e5, -3.8e5),
            (1.57e4, -10.0),
        ] {
            for mv in [80.385f64, 91.1876, 85.0] {
                let point =
                    EwPoint::from_invariants(s, t, mh2 - s - t, mh2, mv * mv, 1e-6).unwrap();
                for (family, crossing) in NEEDED {
                    let target = engine.target(family, &point.crossings()[crossing]).unwrap();
                    for digits in [12, 26] {
                        let (found, _, _) = engine.candidates(&target, digits, 4).unwrap();
                        // Exhaustive: every admissible entry, same mass ratio first.
                        let index = engine.index.read().unwrap();
                        let family_index = &index[family_slot(family)];
                        let group = &family_index.groups[&target.cell];
                        let stride = family_index.stride;
                        let mut same = Vec::new();
                        let mut other = Vec::new();
                        for (id, info) in group.infos.iter().enumerate() {
                            if engine.effective_digits(info) < digits
                                || info.root_sheets != target.sheets
                            {
                                continue;
                            }
                            let cost =
                                transport_cost(&target.z, &group.z[id * stride..(id + 1) * stride]);
                            if cost > engine.options.max_cost
                                || (cost == 0.0 && info.point == target.point)
                            {
                                continue;
                            }
                            if info.point[2] == target.point[2] {
                                same.push((cost, id));
                            } else {
                                other.push((cost, id));
                            }
                        }
                        same.sort_by(|a, b| a.0.total_cmp(&b.0));
                        other.sort_by(|a, b| a.0.total_cmp(&b.0));
                        same.truncate(4);
                        other.truncate(4);
                        let expected: Vec<f64> =
                            same.iter().chain(&other).map(|(cost, _)| *cost).collect();
                        let obtained: Vec<f64> = found.iter().map(|c| c.cost).collect();
                        assert_eq!(obtained, expected, "{family:?} {crossing} {s} {t} {mv}");
                        compared += 1;
                    }
                }
            }
        }
        assert_eq!(compared, 5 * 3 * 7 * 2);
    }
}
