//! Live progress and clean cancellation of a computation: [`Monitor`].
//!
//! A monitor observes the work of the calls made inside [`Monitor::run`] on the same
//! thread (pp_hj carries it into its own worker pools): how many points and master-integral
//! transports a call has to do and has done, the Taylor charts the transports built, and
//! the current stage. [`Monitor::cancel`], from any thread, stops that work: the calls
//! check the monitor between points, between transports and wherever they check their
//! wall-clock caps (before every Taylor chart of a transport, between the stages of an
//! electroweak point, during the one-time construction of a transport kernel), so a call
//! returns [`crate::Error::Cancelled`] within about one Taylor chart (well below a second
//! for the two-loop QCD kernel). Nothing partial is returned; what finished before the
//! cancellation stays in the caches (transported master integrals, form factors), what
//! did not is not recorded (no remembered failure, no half-built kernel), so the
//! calculator stays usable and a later call returns exactly what an uninterrupted call
//! returns.
//!
//! ```no_run
//! use pp_hj::calculator::{Calculator, NamedTerm};
//! use pp_hj::matrix_element::{AlphaS, HelicitySelection};
//! use pp_hj::progress::Monitor;
//!
//! let calculator = Calculator::new()?;
//! let terms = [NamedTerm::parse("2Re(ytqcd top*)")?];
//! let points = calculator.invariants(vec![1.0e6, 4.0e5], vec![-3.0e5, -1.0e5])?;
//! let monitor = Monitor::new();
//! let watcher = monitor.clone();
//! std::thread::spawn(move || loop {
//!     let now = watcher.snapshot();
//!     eprintln!("{now}");
//!     if now.finished() {
//!         break;
//!     }
//!     // watcher.cancel() stops the call: it then returns Error::Cancelled
//!     std::thread::sleep(std::time::Duration::from_millis(200));
//! });
//! let values = monitor.run(|| {
//!     calculator.evaluate(&terms, &points, AlphaS::Reference, HelicitySelection::Summed)
//! })?;
//! # Ok::<(), pp_hj::Error>(())
//! ```
//!
//! A cancelled monitor stays cancelled (it is a one-shot token, like the cancellation
//! tokens of async runtimes): give every call its own monitor, or [`Monitor::reset`] it
//! before the next call. Without a monitor (calls outside [`Monitor::run`]) nothing is
//! counted and nothing can be cancelled.
//!
//! The Python module runs every evaluation on a worker thread under a monitor while the
//! calling thread polls it about ten times a second, checks Python's signals (Ctrl-C,
//! marimo's and Jupyter's interrupt buttons) and feeds a progress display.
//!
//! # Set-up stages
//!
//! Some constructions are made once, by the first call that needs them, and can take from
//! seconds to more than a minute: the compiled coefficient functions of a QCD amplitude set
//! (for the process, or read from the evaluator cache of the machine), the compiled
//! projection and the engine of the electroweak amplitudes, a transport kernel (for the
//! process: every calculator uses it). Each is a [`Setup`]: what is built, how long it is
//! kept ([`Kept`]) and how long it took where it was measured. [`begin_setup`] announces it
//! as the stage [`Stage::Setup`] with the sentence [`Setup::announcement`] as its detail,
//! so that every display says the same thing; when the construction is over the monitor's
//! [`Snapshot::setups`] and the process-wide [`setup_log`] hold what it took
//! ([`SetupRecord`]). The log is what shows that nothing is built before the first call
//! that needs it, and nothing twice.

use std::cell::RefCell;
use std::fmt;
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError, TryLockError, Weak};
use std::thread::ThreadId;
use std::time::{Duration, Instant};

use serde::Serialize;

use crate::{Error, Result};

/// What a monitored computation is doing.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize)]
pub enum Stage {
    /// Nothing reported yet.
    #[default]
    Idle,
    /// One-time work: loading banks, building an electroweak engine or a transport kernel.
    Setup,
    /// Obtaining the master integrals of the QCD pieces: bank nodes and transports.
    Transports,
    /// Evaluating the coefficients of the QCD pieces at the points.
    FormFactors,
    /// Evaluating the electroweak amplitudes at the points.
    Electroweak,
    /// Downloading, checking, installing or packing a grid ([`crate::grids`]; progress in
    /// bytes).
    Grid,
    /// The computation returned (successfully, with an error, or cancelled).
    Finished,
}

impl Stage {
    const ALL: [Stage; 7] = [
        Stage::Idle,
        Stage::Setup,
        Stage::Transports,
        Stage::FormFactors,
        Stage::Electroweak,
        Stage::Finished,
        Stage::Grid,
    ];

    /// A short name: `idle`, `setup`, `transports`, `form factors`, `electroweak`, `grid`,
    /// `finished`.
    pub fn name(self) -> &'static str {
        match self {
            Stage::Idle => "idle",
            Stage::Setup => "setup",
            Stage::Transports => "transports",
            Stage::FormFactors => "form factors",
            Stage::Electroweak => "electroweak",
            Stage::Grid => "grid",
            Stage::Finished => "finished",
        }
    }

    fn code(self) -> u8 {
        Stage::ALL.iter().position(|&s| s == self).unwrap_or(0) as u8
    }

    fn from_code(code: u8) -> Stage {
        Stage::ALL.get(usize::from(code)).copied().unwrap_or_default()
    }
}

impl fmt::Display for Stage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// The kind of construction a set-up stage makes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize)]
pub enum SetupKind {
    /// The compiled coefficient functions of one QCD amplitude set at one loop order.
    Coefficients,
    /// The electroweak engine of a calculator, with the compiled projection onto the form
    /// factors when the process has none yet.
    ElectroweakEngine,
    /// A transport kernel of the QCD master integrals.
    TransportKernel,
    /// The general route of the QCD master integrals.
    GeneralRoute,
}

impl SetupKind {
    /// A short name: `coefficients`, `electroweak engine`, `transport kernel`, `general route`.
    pub fn name(self) -> &'static str {
        match self {
            SetupKind::Coefficients => "coefficients",
            SetupKind::ElectroweakEngine => "electroweak engine",
            SetupKind::TransportKernel => "transport kernel",
            SetupKind::GeneralRoute => "general route",
        }
    }
}

/// How long what a set-up stage builds is kept, which is how often the stage runs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize)]
pub enum Kept {
    /// By the process: until it ends, for every calculator of it. In the browser build the
    /// process is the page, so until the page is closed or loaded again.
    Process,
    /// In the evaluator cache ([`crate::ew::projection::evaluator_cache_dir`]) where it
    /// outlives the process: natively a directory on disk of this machine, which later
    /// processes read; in the browser build the storage of the browser, when the page keeps
    /// the cache there between visits ([`crate::setup::KEPT_VARIABLE`]).
    Machine,
    /// By the calculator that built it: another calculator builds its own.
    Calculator,
}

impl Kept {
    /// A short name: `process`, `machine`, `calculator`.
    pub fn name(self) -> &'static str {
        match self {
            Kept::Process => "process",
            Kept::Machine => "machine",
            Kept::Calculator => "calculator",
        }
    }

    /// How often the stage runs, in the words of its announcement: `once per process` or,
    /// in the browser build, `once per visit of the page`; `once on this machine` or, in the
    /// browser build, `once in this browser`; `once per calculator`.
    pub fn once(self) -> &'static str {
        match self {
            Kept::Process if crate::platform::WEBASSEMBLY => "once per visit of the page",
            Kept::Process => "once per process",
            Kept::Machine if crate::platform::WEBASSEMBLY => "once in this browser",
            Kept::Machine => "once on this machine",
            Kept::Calculator => "once per calculator",
        }
    }
}

/// A set-up stage: a construction made once, by the first call that needs it (module
/// documentation, "Set-up stages").
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Setup {
    /// The kind of construction.
    pub kind: SetupKind,
    /// The loop order of the amplitudes it serves: 1 or 2.
    pub loops: u8,
    /// What it is for: the subprocess of coefficient functions (`g g > H g`), the mass of a
    /// general route's equations (`top mass`, `bottom mass`, `any mass` where the mass ratio
    /// is a coordinate; [`crate::setup::RouteMass`]), else empty.
    pub subject: String,
    /// What the stage does, as its announcement starts: `compiling the two-loop coefficient
    /// functions of g g > H g for their first use`.
    pub doing: String,
    /// The same in the past tense, for the report of a finished stage: `compiled the
    /// two-loop coefficient functions of g g > H g`.
    pub done: String,
    /// How long what it builds is kept.
    pub kept: Kept,
    /// How long the stage took where we measured it, on the platform of this build (`35 to
    /// 50 s`); `None` where it was not measured. A measurement on our host, not a bound.
    pub measured: Option<&'static str>,
    /// What else it costs, in words (the memory it takes in the browser build).
    pub cost: Option<&'static str>,
}

impl Setup {
    /// The sentence that announces the stage, its detail in a [`Snapshot`]: what is built,
    /// that it is built once and for what, and how long it took where it was measured, for
    /// example `compiling the two-loop coefficient functions of g g > H g for their first
    /// use, once per visit of the page (30 to 50 s in our measurements; memory grows by about
    /// 0.9 GiB)`.
    pub fn announcement(&self) -> String {
        let mut text = format!("{}, {}", self.doing, self.kept.once());
        let notes: Vec<String> = [self.measured.map(|range| format!("{range} in our measurements")), self.cost.map(str::to_owned)]
            .into_iter()
            .flatten()
            .collect();
        if !notes.is_empty() {
            text.push_str(&format!(" ({})", notes.join("; ")));
        }
        text
    }
}

/// A set-up stage that is over: what was built and the seconds it took.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct SetupRecord {
    /// The stage.
    pub setup: Setup,
    /// The wall-clock seconds of the construction.
    pub seconds: f64,
}

impl fmt::Display for SetupRecord {
    /// `compiled the two-loop coefficient functions of g g > H g in 41.3 s (once per visit of
    /// the page)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} in {:.1} s ({})", self.setup.done, self.seconds, self.setup.kept.once())
    }
}

/// Every set-up stage this process has finished, in order.
static SETUP_LOG: Mutex<Vec<SetupRecord>> = Mutex::new(Vec::new());

/// The set-up stages this process has finished, in the order in which they ended, whether
/// a monitor watched them or not. A construction that failed or was cancelled is not in it.
pub fn setup_log() -> Vec<SetupRecord> {
    SETUP_LOG.lock().unwrap_or_else(PoisonError::into_inner).clone()
}

/// A set-up stage in progress ([`begin_setup`]). Dropping it puts the stage of the monitor
/// back to what it was before the announcement.
#[derive(Debug)]
#[must_use = "a set-up stage is ended with `end`, which records it"]
pub struct SetupStage {
    setup: Option<Setup>,
    monitor: Option<Monitor>,
    before: Option<(Stage, String)>,
    clock: Instant,
}

/// Announce a set-up stage to this thread's monitor, if any, and start its clock. The
/// announcement runs the monitor's poll at once ([`Monitor::set_stage`]): call this while
/// nothing is held that a progress display's own pp_hj call could need, never inside the
/// slot the construction fills. Then check [`SetupStage::check`], run the construction and
/// end the stage with [`SetupStage::end`].
pub fn begin_setup(setup: Setup) -> SetupStage {
    let monitor = current();
    let before = monitor.as_ref().map(|m| (m.stage(), m.snapshot().detail));
    if let Some(monitor) = &monitor {
        // before the announcement, which runs the monitor's poll
        monitor.shared.setup_brief.store(setup.measured.is_none(), Ordering::SeqCst);
        monitor.set_stage(Stage::Setup, setup.announcement());
    }
    SetupStage {
        setup: Some(setup),
        monitor,
        before,
        clock: Instant::now(),
    }
}

impl SetupStage {
    /// `Err(Error::Cancelled)` when the monitor was cancelled, for instance by the display
    /// that the announcement called: a construction that cannot be interrupted is then not
    /// started.
    ///
    /// # Errors
    /// [`crate::Error::Cancelled`] when cancelled.
    pub fn check(&self) -> Result<()> {
        self.monitor.as_ref().map_or(Ok(()), Monitor::check)
    }

    /// The monitor the stage was announced to.
    pub fn monitor(&self) -> Option<&Monitor> {
        self.monitor.as_ref()
    }

    /// The construction turned out to be `setup`, not the one announced: [`Self::end`] then
    /// records `setup`. An announcement is made before the construction and goes by what it
    /// finds (a file in the evaluator cache means "reading"); a file that fails its checks
    /// is compiled again, and the record must not call that a read. No display is called
    /// here.
    pub fn turned_out(&mut self, setup: Setup) {
        if self.setup.is_some() {
            self.setup = Some(setup);
        }
    }

    /// The stage is over. With `built` (this call made the construction, and it succeeded)
    /// it is recorded with the seconds since the announcement, in the monitor's
    /// [`Snapshot::setups`] and in the process-wide [`setup_log`]; not when the construction
    /// failed, was cancelled, or was found made by another call meanwhile. The monitor's
    /// stage goes back to what it was, and a recorded stage runs the monitor's poll at once
    /// (as [`Monitor::poll_now`] does, without starting its interval anew), so that a display
    /// says without delay that the one-time work is over: like [`begin_setup`], call this
    /// while nothing is held that a display's own pp_hj call could need.
    pub fn end(mut self, built: bool) {
        let record = self.setup.take().filter(|_| built).map(|setup| SetupRecord {
            setup,
            seconds: self.clock.elapsed().as_secs_f64(),
        });
        self.restore();
        if let Some(record) = record {
            if let Some(monitor) = &self.monitor {
                monitor.shared.setups.lock().unwrap_or_else(PoisonError::into_inner).push(record.clone());
            }
            SETUP_LOG.lock().unwrap_or_else(PoisonError::into_inner).push(record);
            if let Some(monitor) = &self.monitor {
                monitor.poll_aside();
            }
        }
    }

    /// Put the monitor's stage back, without a poll.
    fn restore(&mut self) {
        if let (Some(monitor), Some((stage, detail))) = (&self.monitor, self.before.take()) {
            monitor.shared.setup_brief.store(false, Ordering::SeqCst);
            monitor.shared.stage.store(stage.code(), Ordering::SeqCst);
            *monitor.shared.detail.lock().unwrap_or_else(PoisonError::into_inner) = detail;
        }
    }
}

impl Drop for SetupStage {
    fn drop(&mut self) {
        self.restore();
    }
}

/// The state of a [`Monitor`] at one moment ([`Monitor::snapshot`]). Every counter only
/// grows during a call; the totals grow as the call announces work (a call with several
/// pieces announces the points of each piece when it starts on it).
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Snapshot {
    /// The current stage.
    pub stage: Stage,
    /// What the stage works on (a piece and subprocess, the electroweak boson, the kernel
    /// being built), possibly empty.
    pub detail: String,
    /// Points evaluated by the slow providers (QCD form factors, electroweak amplitudes;
    /// a point counts once per piece or boson).
    pub points_done: usize,
    /// Points announced so far.
    pub points_total: usize,
    /// Transports of master integrals finished (or found unnecessary).
    pub transports_done: usize,
    /// Transports of master integrals announced so far.
    pub transports_planned: usize,
    /// Taylor charts the transports have built so far.
    pub charts: usize,
    /// Bytes processed by a grid operation (downloaded, hashed, extracted, compressed).
    pub bytes_done: u64,
    /// Bytes announced by a grid operation.
    pub bytes_total: u64,
    /// Whether the monitor was cancelled.
    pub cancelled: bool,
    /// Seconds since the monitor was created, reset or last entered by [`Monitor::run`].
    pub elapsed: f64,
    /// The set-up stages finished since the clock of `elapsed` started, in order (module
    /// documentation, "Set-up stages"): one-time constructions, and what each took. Their
    /// seconds are part of `elapsed`.
    pub setups: Vec<SetupRecord>,
    /// Whether the set-up stage in progress is a brief one: one that states no duration
    /// ([`Setup::measured`]), such as compiled evaluators read back from the evaluator cache
    /// in a fraction of a second. A display has no reason to announce such a stage on a line
    /// of its own, or to appear for it before its usual delay. `false` outside a set-up
    /// stage.
    pub setup_brief: bool,
}

impl Snapshot {
    /// Whether the monitored call has returned.
    pub fn finished(&self) -> bool {
        self.stage == Stage::Finished
    }

    /// The fraction of the announced work that is done, in `[0, 1]` (transports and points
    /// counted alike; `None` before any work is announced).
    pub fn fraction(&self) -> Option<f64> {
        if self.bytes_total > 0 {
            return Some((self.bytes_done as f64 / self.bytes_total as f64).min(1.0));
        }
        let total = self.points_total + self.transports_planned;
        (total > 0).then(|| ((self.points_done + self.transports_done) as f64 / total as f64).min(1.0))
    }
}

impl fmt::Display for Snapshot {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.stage)?;
        if !self.detail.is_empty() {
            write!(f, " ({})", self.detail)?;
        }
        if self.transports_planned > 0 {
            write!(
                f,
                ", transports {}/{} ({} charts)",
                self.transports_done, self.transports_planned, self.charts
            )?;
        }
        if self.points_total > 0 {
            write!(f, ", points {}/{}", self.points_done, self.points_total)?;
        }
        if self.bytes_total > 0 {
            write!(
                f,
                ", {:.2}/{:.2} GB",
                self.bytes_done as f64 / 1e9,
                self.bytes_total as f64 / 1e9
            )?;
        }
        write!(f, ", {:.1} s", self.elapsed)?;
        if !self.setups.is_empty() {
            write!(f, ", of which {:.1} s one-time set-up", self.setups.iter().map(|record| record.seconds).sum::<f64>())?;
        }
        if self.cancelled {
            f.write_str(", cancelled")?;
        }
        Ok(())
    }
}

#[derive(Debug)]
struct Shared {
    cancelled: AtomicBool,
    stage: AtomicU8,
    detail: Mutex<String>,
    points_done: AtomicUsize,
    points_total: AtomicUsize,
    transports_done: AtomicUsize,
    transports_planned: AtomicUsize,
    charts: AtomicUsize,
    bytes_done: AtomicU64,
    bytes_total: AtomicU64,
    start: Mutex<Instant>,
    /// The set-up stages finished under this monitor ([`SetupStage::end`]).
    setups: Mutex<Vec<SetupRecord>>,
    /// Whether the set-up stage in progress is a brief one ([`Snapshot::setup_brief`]).
    setup_brief: AtomicBool,
    /// Flags of running RustFlow transports and electroweak points that
    /// [`Monitor::cancel`] sets (weak: a finished transport drops its flag).
    links: Mutex<Vec<Weak<AtomicBool>>>,
    /// Whether [`Self::poll`] is set (a fast path for the checks).
    polled: AtomicBool,
    poll: Mutex<Option<Arc<Poll>>>,
}

/// A function that the checks of the monitored calls run on one thread
/// ([`Monitor::poll_on_this_thread`]).
struct Poll {
    thread: ThreadId,
    interval: Duration,
    last: Mutex<Option<Instant>>,
    call: Box<dyn Fn(&Snapshot) -> bool + Send + Sync>,
}

impl fmt::Debug for Poll {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Poll").field("thread", &self.thread).field("interval", &self.interval).finish_non_exhaustive()
    }
}

impl Default for Shared {
    fn default() -> Self {
        Shared {
            cancelled: AtomicBool::new(false),
            stage: AtomicU8::new(Stage::Idle.code()),
            detail: Mutex::new(String::new()),
            points_done: AtomicUsize::new(0),
            points_total: AtomicUsize::new(0),
            transports_done: AtomicUsize::new(0),
            transports_planned: AtomicUsize::new(0),
            charts: AtomicUsize::new(0),
            bytes_done: AtomicU64::new(0),
            bytes_total: AtomicU64::new(0),
            start: Mutex::new(Instant::now()),
            setups: Mutex::new(Vec::new()),
            setup_brief: AtomicBool::new(false),
            links: Mutex::new(Vec::new()),
            polled: AtomicBool::new(false),
            poll: Mutex::new(None),
        }
    }
}

/// A handle that observes and cancels computations (module documentation). Clones share
/// the same state; it is `Send` and `Sync`.
#[derive(Clone, Debug, Default)]
pub struct Monitor {
    shared: Arc<Shared>,
}

impl Monitor {
    /// A new monitor: idle, nothing counted, not cancelled.
    pub fn new() -> Monitor {
        Monitor::default()
    }

    /// Run `work` on this thread under this monitor: the pp_hj calls inside it report
    /// to the monitor and stop with [`crate::Error::Cancelled`] once it is cancelled.
    /// Restarts the clock of [`Snapshot::elapsed`] and forgets the set-up stages of an
    /// earlier run, whose seconds were part of that run's; the stage is [`Stage::Finished`]
    /// when `work` returns. Nested runs use the innermost monitor.
    pub fn run<T>(&self, work: impl FnOnce() -> T) -> T {
        *self.shared.start.lock().unwrap_or_else(|e| e.into_inner()) = Instant::now();
        self.shared.setups.lock().unwrap_or_else(|e| e.into_inner()).clear();
        let result = scoped(Some(self), work);
        self.set_stage(Stage::Finished, "");
        result
    }

    /// Cancel the monitored computations (from any thread): they stop at their next
    /// check and return [`crate::Error::Cancelled`]. The monitor stays cancelled until
    /// [`Self::reset`].
    pub fn cancel(&self) {
        self.shared.cancelled.store(true, Ordering::SeqCst);
        let links = self.shared.links.lock().unwrap_or_else(|e| e.into_inner());
        for flag in links.iter().filter_map(Weak::upgrade) {
            flag.store(true, Ordering::SeqCst);
        }
    }

    /// Whether the monitor was cancelled.
    pub fn is_cancelled(&self) -> bool {
        self.shared.cancelled.load(Ordering::SeqCst)
    }

    /// `Err(Error::Cancelled)` once the monitor is cancelled.
    ///
    /// # Errors
    /// [`crate::Error::Cancelled`] when cancelled.
    pub fn check(&self) -> Result<()> {
        if self.is_cancelled() { Err(cancelled_error()) } else { Ok(()) }
    }

    /// Forget the counts, the stage and the cancellation, and restart the clock (for a
    /// monitor reused for another call; not while a call runs under it).
    pub fn reset(&self) {
        let s = &self.shared;
        s.cancelled.store(false, Ordering::SeqCst);
        s.stage.store(Stage::Idle.code(), Ordering::SeqCst);
        s.detail.lock().unwrap_or_else(|e| e.into_inner()).clear();
        for counter in [&s.points_done, &s.points_total, &s.transports_done, &s.transports_planned, &s.charts] {
            counter.store(0, Ordering::SeqCst);
        }
        s.bytes_done.store(0, Ordering::SeqCst);
        s.bytes_total.store(0, Ordering::SeqCst);
        *s.start.lock().unwrap_or_else(|e| e.into_inner()) = Instant::now();
        s.setups.lock().unwrap_or_else(|e| e.into_inner()).clear();
        s.links.lock().unwrap_or_else(|e| e.into_inner()).clear();
    }

    /// The current state.
    pub fn snapshot(&self) -> Snapshot {
        let s = &self.shared;
        Snapshot {
            stage: Stage::from_code(s.stage.load(Ordering::SeqCst)),
            detail: s.detail.lock().unwrap_or_else(|e| e.into_inner()).clone(),
            points_done: s.points_done.load(Ordering::SeqCst),
            points_total: s.points_total.load(Ordering::SeqCst),
            transports_done: s.transports_done.load(Ordering::SeqCst),
            transports_planned: s.transports_planned.load(Ordering::SeqCst),
            charts: s.charts.load(Ordering::SeqCst),
            bytes_done: s.bytes_done.load(Ordering::SeqCst),
            bytes_total: s.bytes_total.load(Ordering::SeqCst),
            cancelled: self.is_cancelled(),
            elapsed: s.start.lock().unwrap_or_else(|e| e.into_inner()).elapsed().as_secs_f64(),
            setups: s.setups.lock().unwrap_or_else(|e| e.into_inner()).clone(),
            setup_brief: s.setup_brief.load(Ordering::SeqCst),
        }
    }

    /// The set-up stage in progress turned out to be `setup` (a kernel file announced as a
    /// read failed its checks, and the kernel is built instead): its sentence and whether it
    /// is brief become those of `setup`. Unlike [`Self::set_stage`] this runs no poll, so it
    /// may be called while the slot of the construction is held; the record is corrected by
    /// [`SetupStage::turned_out`].
    pub(crate) fn reannounce(&self, setup: &Setup) {
        if self.stage() == Stage::Setup {
            self.shared.setup_brief.store(setup.measured.is_none(), Ordering::SeqCst);
            *self.shared.detail.lock().unwrap_or_else(PoisonError::into_inner) = setup.announcement();
        }
    }

    /// Report the current stage and what it works on (for providers). A set-up stage is a
    /// construction that does not come back to the checks for a while (an electroweak
    /// engine, a transport kernel, compiled coefficients): a monitor polled on this thread
    /// is polled at once ([`Self::poll_now`]), so that its display names the construction
    /// before the thread goes silent. Announce one with [`begin_setup`], which also words
    /// it and records what it took.
    pub fn set_stage(&self, stage: Stage, detail: impl Into<String>) {
        self.shared.stage.store(stage.code(), Ordering::SeqCst);
        *self.shared.detail.lock().unwrap_or_else(|e| e.into_inner()) = detail.into();
        if stage == Stage::Setup {
            self.poll_now();
        }
    }

    /// The current stage.
    pub fn stage(&self) -> Stage {
        Stage::from_code(self.shared.stage.load(Ordering::SeqCst))
    }

    /// Announce `n` more points (for providers).
    pub fn add_points(&self, n: usize) {
        self.shared.points_total.fetch_add(n, Ordering::SeqCst);
    }

    /// Report `n` more points done (for providers).
    pub fn points_done(&self, n: usize) {
        self.shared.points_done.fetch_add(n, Ordering::SeqCst);
    }

    /// Announce `n` more transports (for providers).
    pub fn add_transports(&self, n: usize) {
        self.shared.transports_planned.fetch_add(n, Ordering::SeqCst);
    }

    /// Report `n` more transports done (for providers).
    pub fn transports_done(&self, n: usize) {
        self.shared.transports_done.fetch_add(n, Ordering::SeqCst);
    }

    /// The transports done so far.
    pub fn transports_finished(&self) -> usize {
        self.shared.transports_done.load(Ordering::SeqCst)
    }

    /// Report `n` more Taylor charts built (for transports).
    pub fn add_charts(&self, n: usize) {
        self.shared.charts.fetch_add(n, Ordering::SeqCst);
    }

    /// Announce `n` more bytes of a grid operation (a step of it: the bytes of each step
    /// add up).
    pub fn add_bytes(&self, n: u64) {
        self.shared.bytes_total.fetch_add(n, Ordering::SeqCst);
    }

    /// Report `n` more bytes processed by a grid operation.
    pub fn bytes_done(&self, n: u64) {
        self.shared.bytes_done.fetch_add(n, Ordering::SeqCst);
    }

    /// Have the checks of the monitored calls that run on the calling thread (between
    /// points and transports, before every Taylor chart) call `poll` with the current
    /// state, at most once per `interval`; `poll` returning `true` cancels the monitor.
    /// This is for hosts whose own checks must run on this thread while the work cannot
    /// leave it (Python's signal handlers when Symbolica is not licensed and the work must
    /// stay on the thread that owns it). [`Self::clear_poll`] removes it.
    ///
    /// `poll` runs inside the call it reports on, at its checks, without this monitor as
    /// the thread's monitor. pp_hj runs it while it holds nothing that another call could
    /// need, except what belongs to the request in flight: `poll` may evaluate with another
    /// calculator, but must not call the calculator it reports on (for the request in flight
    /// that call waits for the one it interrupted, [`lock`]).
    pub fn poll_on_this_thread(&self, interval: Duration, poll: impl Fn(&Snapshot) -> bool + Send + Sync + 'static) {
        *self.shared.poll.lock().unwrap_or_else(|e| e.into_inner()) = Some(Arc::new(Poll {
            thread: std::thread::current().id(),
            interval,
            last: Mutex::new(None),
            call: Box::new(poll),
        }));
        self.shared.polled.store(true, Ordering::SeqCst);
    }

    /// Remove the function of [`Self::poll_on_this_thread`].
    pub fn clear_poll(&self) {
        self.shared.polled.store(false, Ordering::SeqCst);
        *self.shared.poll.lock().unwrap_or_else(|e| e.into_inner()) = None;
    }

    /// Run the function of [`Self::poll_on_this_thread`] if this is its thread and its
    /// interval has passed (called by the checks).
    pub fn poll(&self) {
        self.poll_within(true, true);
    }

    /// Run the function of [`Self::poll_on_this_thread`] if this is its thread, whatever
    /// its interval: before a stretch of work without checks.
    pub fn poll_now(&self) {
        self.poll_within(false, true);
    }

    /// As [`Self::poll_now`], without starting the interval anew: for a state worth showing
    /// at once (a set-up stage is over) that must not delay the poll of the next check,
    /// which the work counts on where it times itself (the cap of a transport is looked at
    /// again after the display of a chart).
    fn poll_aside(&self) {
        self.poll_within(false, false);
    }

    fn poll_within(&self, interval: bool, stamp: bool) {
        if !self.shared.polled.load(Ordering::Relaxed) {
            return;
        }
        let Some(poll) = self.shared.poll.lock().unwrap_or_else(|e| e.into_inner()).clone() else {
            return;
        };
        if std::thread::current().id() != poll.thread {
            return;
        }
        if interval || stamp {
            let mut last = poll.last.lock().unwrap_or_else(|e| e.into_inner());
            if interval && last.is_some_and(|at| at.elapsed() < poll.interval) {
                return;
            }
            *last = Some(Instant::now());
        }
        // The function runs without a monitor on this thread: pp_hj calls that it makes itself
        // (a display that evaluates a point) are not counted into the call it reports on, and
        // their checks do not run this poll again from inside it.
        let snapshot = self.snapshot();
        if scoped(None, || (poll.call)(&snapshot)) {
            self.cancel();
        }
    }

    /// Let [`Self::cancel`] also set `flag` (the cancellation flag of a RustFlow run, the
    /// cap of an electroweak point), at once if the monitor is cancelled already. The
    /// monitor keeps a weak reference: dropping the flag ends the link.
    pub fn link(&self, flag: &Arc<AtomicBool>) {
        let mut links = self.shared.links.lock().unwrap_or_else(|e| e.into_inner());
        links.retain(|link| link.strong_count() > 0);
        links.push(Arc::downgrade(flag));
        drop(links);
        if self.is_cancelled() {
            flag.store(true, Ordering::SeqCst);
        }
    }
}

fn cancelled_error() -> Error {
    Error::Cancelled("the computation was cancelled before it finished".into())
}

thread_local! {
    static CURRENT: RefCell<Option<Monitor>> = const { RefCell::new(None) };
}

/// The monitor of the computation running on this thread, if any.
pub fn current() -> Option<Monitor> {
    CURRENT.with(|current| current.borrow().clone())
}

/// Run `work` with `monitor` as this thread's monitor (`None`: none), restoring the
/// previous one afterwards, also when `work` panics. Work handed to other threads (a
/// rayon pool, a spawned thread) must carry the monitor along with this function; pp_hj
/// does so for its own pools.
pub fn scoped<T>(monitor: Option<&Monitor>, work: impl FnOnce() -> T) -> T {
    struct Restore(Option<Monitor>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let previous = self.0.take();
            CURRENT.with(|current| *current.borrow_mut() = previous);
        }
    }
    let previous = CURRENT.with(|current| current.replace(monitor.cloned()));
    let _restore = Restore(previous);
    work()
}

/// `Err(Error::Cancelled)` when this thread's monitor is cancelled (`Ok` without one).
///
/// # Errors
/// [`crate::Error::Cancelled`] when cancelled.
pub fn check() -> Result<()> {
    match current() {
        Some(monitor) => {
            monitor.poll();
            monitor.check()
        }
        None => Ok(()),
    }
}

/// Whether this thread's monitor is cancelled (`false` without one).
pub fn cancelled() -> bool {
    current().is_some_and(|monitor| monitor.is_cancelled())
}

/// Run `report` on this thread's monitor, if any.
pub fn report(report: impl FnOnce(&Monitor)) {
    if let Some(monitor) = current() {
        report(&monitor);
    }
}

/// Whether an error is a cancellation.
pub fn is_cancellation(error: &Error) -> bool {
    matches!(error, Error::Cancelled(_))
}

/// How often [`lock`] checks the monitor while it waits.
const LOCK_POLL: Duration = Duration::from_millis(10);

/// Lock `mutex`, which another call may hold for long (a transport in flight, a kernel
/// being built), checking this thread's monitor while waiting: a cancelled call stops
/// waiting with [`crate::Error::Cancelled`], and the host's poll runs
/// ([`Monitor::poll_on_this_thread`]). Without a monitor it waits as [`Mutex::lock`]. A
/// poisoned mutex is taken as it is.
///
/// On a platform without threads ([`crate::platform::THREADS`]) a mutex that is held is
/// held by a call further up this very thread: a progress display that called pp_hj again
/// for what the call it reports on has in flight. Waiting would never end, so that is an
/// error at once, where the platform's mutex tells: Emscripten's C library without threads
/// (the Pyodide wheel) grants a mutex to the thread that already holds it, so there such a
/// call goes on and repeats the work in flight. pp_hj therefore holds no mutex with data
/// behind it while a monitor's poll can run, only the markers of requests in flight.
///
/// # Errors
/// [`crate::Error::Cancelled`] when the monitor is cancelled while waiting;
/// [`crate::Error::Unsupported`] for a held mutex on a platform without threads whose
/// mutex reports it.
pub fn lock<T>(mutex: &Mutex<T>) -> Result<MutexGuard<'_, T>> {
    let monitor = current();
    if monitor.is_none() && crate::platform::THREADS {
        return Ok(mutex.lock().unwrap_or_else(PoisonError::into_inner));
    }
    loop {
        match mutex.try_lock() {
            Ok(guard) => return Ok(guard),
            Err(TryLockError::Poisoned(poisoned)) => return Ok(poisoned.into_inner()),
            Err(TryLockError::WouldBlock) => {
                let Some(monitor) = monitor.as_ref().filter(|_| crate::platform::THREADS) else {
                    return Err(Error::Unsupported(
                        "a pp_hj call was made from inside another one that is still running (from its progress \
                         display) and needs what that one holds; this build has one thread and cannot wait for it: \
                         a progress display must not call the calculator it reports on"
                            .into(),
                    ));
                };
                monitor.poll();
                monitor.check()?;
                std::thread::sleep(LOCK_POLL);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_wait_for_a_held_lock_stops_when_cancelled() {
        let mutex = Mutex::new(0);
        // without a monitor and uncontended: the lock at once
        *lock(&mutex).expect("free") += 1;
        let held = mutex.lock().expect("held");
        let monitor = Monitor::new();
        let waiter = monitor.clone();
        let mutex = &mutex;
        std::thread::scope(|scope| {
            let waiting = scope.spawn(move || waiter.run(|| lock(mutex).map(|guard| *guard)));
            std::thread::sleep(Duration::from_millis(50));
            monitor.cancel();
            let result = waiting.join().expect("the waiter");
            assert!(matches!(result, Err(Error::Cancelled(_))), "{result:?}");
        });
        assert_eq!(*held, 1);
    }

    /// A kernel file announced as a read that fails its checks is built instead: the
    /// stage's sentence and briefness become the construction's, with no poll, and the
    /// record says built.
    #[test]
    fn a_read_that_turns_into_a_construction_is_announced_again() {
        let monitor = Monitor::new();
        monitor.run(|| {
            let mut stage = begin_setup(crate::setup::transport_kernel(2, 1, true));
            let before = current().expect("a monitor").snapshot();
            assert_eq!(before.stage, Stage::Setup);
            assert!(before.setup_brief && before.detail.starts_with("reading the two-loop"), "{before:?}");
            let build = crate::setup::transport_kernel(2, 1, false);
            current().expect("a monitor").reannounce(&build);
            let during = current().expect("a monitor").snapshot();
            assert!(!during.setup_brief, "a construction of the two-loop kernel is not brief");
            assert_eq!(during.detail, build.announcement());
            stage.turned_out(build.clone());
            stage.end(true);
            let after = current().expect("a monitor").snapshot();
            assert!(!after.setup_brief);
            assert_eq!(after.setups.last().map(|record| record.setup.done.clone()), Some(build.done.clone()));
        });
        // outside a set-up stage it changes nothing
        let idle = Monitor::new();
        idle.reannounce(&crate::setup::transport_kernel(2, 1, false));
        assert!(idle.snapshot().detail.is_empty() && !idle.snapshot().setup_brief);
    }

    #[test]
    fn counters_stages_and_cancellation() {
        let monitor = Monitor::new();
        assert!(check().is_ok());
        let inner = monitor.run(|| {
            report(|m| {
                m.set_stage(Stage::Transports, "two-loop top");
                m.add_transports(3);
                m.transports_done(1);
                m.add_charts(5);
                m.add_points(4);
                m.points_done(2);
            });
            let snapshot = current().expect("a monitor").snapshot();
            assert_eq!(snapshot.stage, Stage::Transports);
            assert_eq!(snapshot.detail, "two-loop top");
            assert_eq!((snapshot.transports_done, snapshot.transports_planned, snapshot.charts), (1, 3, 5));
            assert_eq!((snapshot.points_done, snapshot.points_total), (2, 4));
            assert_eq!(snapshot.fraction(), Some(3.0 / 7.0));
            let flag = Arc::new(AtomicBool::new(false));
            current().expect("a monitor").link(&flag);
            assert!(check().is_ok());
            current().expect("a monitor").cancel();
            assert!(flag.load(Ordering::SeqCst), "cancel sets the linked flags");
            assert!(matches!(check(), Err(Error::Cancelled(_))));
            // a flag linked after the cancellation is set at once
            let late = Arc::new(AtomicBool::new(false));
            current().expect("a monitor").link(&late);
            assert!(late.load(Ordering::SeqCst));
            // nested runs use the innermost monitor
            Monitor::new().run(|| check().is_ok())
        });
        assert!(inner);
        assert!(current().is_none(), "the monitor is removed after the run");
        let snapshot = monitor.snapshot();
        assert!(snapshot.finished() && snapshot.cancelled);
        assert!(snapshot.to_string().contains("cancelled"));
        monitor.reset();
        let snapshot = monitor.snapshot();
        assert!(!snapshot.cancelled && snapshot.stage == Stage::Idle && snapshot.fraction().is_none());
    }

    #[test]
    fn a_poll_runs_on_its_thread_and_can_cancel() {
        let monitor = Monitor::new();
        let calls = Arc::new(AtomicUsize::new(0));
        let seen = calls.clone();
        monitor.poll_on_this_thread(Duration::ZERO, move |snapshot| {
            seen.fetch_add(1, Ordering::SeqCst);
            snapshot.points_done >= 2
        });
        monitor.run(|| {
            report(|m| m.add_points(3));
            assert!(check().is_ok());
            report(|m| m.points_done(2));
            // another thread's checks do not run the poll
            let other = current();
            std::thread::spawn(move || scoped(other.as_ref(), check)).join().expect("a thread").expect("not polled there");
            assert!(matches!(check(), Err(Error::Cancelled(_))), "the poll cancels");
        });
        assert_eq!(calls.load(Ordering::SeqCst), 2);
        monitor.clear_poll();
        monitor.poll();
        assert_eq!(calls.load(Ordering::SeqCst), 2);
    }

    #[test]
    fn a_set_up_stage_is_shown_at_once() {
        let monitor = Monitor::new();
        let shown = Arc::new(Mutex::new(Vec::new()));
        let seen = shown.clone();
        // an interval that does not pass again during the test
        monitor.poll_on_this_thread(Duration::from_secs(3600), move |snapshot| {
            seen.lock().unwrap().push((snapshot.stage, snapshot.detail.clone()));
            false
        });
        monitor.run(|| {
            assert!(check().is_ok());
            // within the interval: the checks and another stage do not poll
            assert!(check().is_ok());
            report(|m| m.set_stage(Stage::Transports, "master integrals"));
            // a construction that will not check for a while is shown before it starts
            report(|m| m.set_stage(Stage::Setup, "building a kernel"));
            assert!(check().is_ok());
            report(Monitor::poll_now);
        });
        let building = (Stage::Setup, "building a kernel".to_owned());
        assert_eq!(*shown.lock().unwrap(), vec![(Stage::Idle, String::new()), building.clone(), building]);
        // on another thread a set-up stage polls nothing
        let other = monitor.clone();
        std::thread::spawn(move || other.set_stage(Stage::Setup, "elsewhere")).join().expect("a thread");
        assert_eq!(shown.lock().unwrap().len(), 3);
    }

    fn a_setup(what: &str) -> Setup {
        Setup {
            kind: SetupKind::TransportKernel,
            loops: 1,
            subject: String::new(),
            doing: format!("building {what}"),
            done: format!("built {what}"),
            kept: Kept::Calculator,
            measured: Some("2 to 3 s"),
            cost: None,
        }
    }

    #[test]
    fn a_set_up_stage_is_announced_in_words_and_recorded_when_it_is_over() {
        let setup = a_setup("the kernel of a test");
        assert_eq!(setup.announcement(), "building the kernel of a test, once per calculator (2 to 3 s in our measurements)");
        let monitor = Monitor::new();
        let shown = Arc::new(Mutex::new(Vec::new()));
        let seen = shown.clone();
        // an interval that does not pass during the test: only the stage itself polls
        monitor.poll_on_this_thread(Duration::from_secs(3600), move |snapshot| {
            seen.lock().unwrap().push((snapshot.stage, snapshot.detail.clone(), snapshot.setups.len()));
            false
        });
        let before = setup_log().len();
        monitor.run(|| {
            report(|m| m.set_stage(Stage::Transports, "master integrals"));
            // a construction that another call made meanwhile, or that failed: the stage is
            // shown, and nothing is recorded
            let stage = begin_setup(a_setup("nothing"));
            assert!(stage.check().is_ok() && stage.monitor().is_some());
            stage.end(false);
            let now = current().expect("a monitor").snapshot();
            assert_eq!((now.stage, now.detail.as_str(), now.setups.len()), (Stage::Transports, "master integrals", 0));
            // dropped on an early return: the stage goes back all the same
            drop(begin_setup(a_setup("nothing either")));
            assert_eq!(current().expect("a monitor").stage(), Stage::Transports);
            // the construction itself
            let stage = begin_setup(setup.clone());
            std::thread::sleep(Duration::from_millis(20));
            stage.end(true);
        });
        let snapshot = monitor.snapshot();
        assert_eq!(snapshot.setups.len(), 1);
        let record = &snapshot.setups[0];
        assert_eq!(record.setup, setup);
        assert!(record.seconds >= 0.02 && record.seconds < 5.0, "{record:?}");
        let text = record.to_string();
        assert!(text.starts_with("built the kernel of a test in 0.") && text.ends_with(" s (once per calculator)"), "{text}");
        assert!(snapshot.to_string().contains("one-time set-up"), "{snapshot}");
        // the display saw each announcement at once, and the end of the recorded stage at once
        let shown = shown.lock().unwrap().clone();
        let details: Vec<(Stage, &str, usize)> = shown.iter().map(|(stage, detail, done)| (*stage, detail.as_str(), *done)).collect();
        assert_eq!(
            details,
            vec![
                (Stage::Setup, "building nothing, once per calculator (2 to 3 s in our measurements)", 0),
                (Stage::Setup, "building nothing either, once per calculator (2 to 3 s in our measurements)", 0),
                (Stage::Setup, "building the kernel of a test, once per calculator (2 to 3 s in our measurements)", 0),
                (Stage::Transports, "master integrals", 1),
            ]
        );
        // the process-wide log has it too (other tests of this binary may add their own)
        let log = setup_log();
        assert!(log.len() > before && log[before..].iter().any(|logged| logged == record), "{log:?}");
        // without a monitor a stage is recorded in the log alone
        begin_setup(a_setup("something unwatched")).end(true);
        assert!(setup_log().iter().any(|logged| logged.setup.done == "built something unwatched"));
        // a stage that turned out to be another construction is recorded as that one
        monitor.run(|| {
            let mut stage = begin_setup(a_setup("what the cache was thought to hold"));
            stage.turned_out(a_setup("it anew"));
            stage.end(true);
        });
        // a run starts its clock anew, and with it the stages that are part of its seconds
        let again = monitor.snapshot().setups;
        assert_eq!(again.iter().map(|record| record.setup.done.as_str()).collect::<Vec<_>>(), vec!["built it anew"]);
        monitor.run(|| ());
        assert!(monitor.snapshot().setups.is_empty());
        // a reset forgets the stages of the monitor too, and neither forgets those of the process
        monitor.run(|| begin_setup(a_setup("one more")).end(true));
        monitor.reset();
        assert!(monitor.snapshot().setups.is_empty());
        assert!(setup_log().iter().any(|logged| logged == record));
        assert!(setup_log().iter().any(|logged| logged.setup.done == "built it anew"));
    }

    #[test]
    fn a_cancellation_at_the_announcement_is_seen_before_the_construction() {
        let monitor = Monitor::new();
        monitor.poll_on_this_thread(Duration::from_secs(3600), |snapshot| snapshot.stage == Stage::Setup);
        let checked = monitor.run(|| {
            let stage = begin_setup(a_setup("what is never built"));
            let checked = stage.check();
            stage.end(false);
            checked
        });
        assert!(matches!(checked, Err(Error::Cancelled(_))), "{checked:?}");
        assert!(monitor.snapshot().setups.is_empty());
    }

    #[test]
    fn the_monitor_is_restored_after_a_panic() {
        let monitor = Monitor::new();
        let result = std::panic::catch_unwind(|| scoped(Some(&monitor), || panic!("boom")));
        assert!(result.is_err());
        assert!(current().is_none());
    }
}
