//! One transport kernel per system and process ([`pp_hj::masters::kernel`]): every
//! [`KernelTransport`], and so every calculator, uses the kernel that the first transport of
//! the process built. On the shipped subset of the QCD banks (`data/cache/qcd`):
//!
//! * a first construction that is cancelled leaves nothing behind, and the next transport,
//!   of another calculator, builds the kernel;
//! * two transports of their own, asked at once on two threads, build one kernel between
//!   them, and the log of set-up stages has it once; a third one, which waits for that
//!   construction and is cancelled meanwhile, stops waiting at once (the two-loop test, whose
//!   construction takes seconds);
//! * a transport made later builds nothing and returns the bits that the transport that
//!   built the kernel returns, whatever the threads either asks for;
//! * two calculators evaluate a point off the nodes: neither builds a kernel again, and
//!   their values are the same bit for bit;
//! * the general route prepares its differential equations once for two transports, and a
//!   route at a mass ratio that is not the grid's (a job given to the transport directly)
//!   stays with the transport that built it.
//!
//! Each system has one test, which takes its steps in order: a process builds the kernel of
//! a system once, so a second test of the same system would find it built. A kernel that an
//! earlier process stored in the evaluator cache ([`pp_hj::masters::kernel_file`]) would be
//! read instead of built: each test removes the file of its system first, and the
//! construction it tests stores it again. The one-loop
//! kernel takes a tenth of a second. The two-loop test builds the two-loop kernel (8-44 s,
//! and a few seconds more for the construction it cancels) and compiles the two-loop
//! coefficient functions of `g g > H g` where the evaluator cache has none (half a minute):
//! it is ignored and runs with
//! `cargo test --release -p pp_hj --test qcd_kernel_shared -- --ignored`. Its calculators
//! need the one-loop kernel too, so it takes the one-loop steps first when the other test
//! has not ([`one_loop_steps`]).
//!
//! Without a Symbolica licence the bodies run on one shared thread ([`symbolic`]), and what
//! needs two threads at once runs one after the other.

use std::path::PathBuf;
use std::sync::{Arc, Barrier, OnceLock, mpsc};
use std::time::{Duration, Instant};

use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;
use pp_hj::masters::engine::{
    EngineOptions, GeneralRouteTransport, MasterEngine, MasterTransport, MasterVector, TransportBudget, TransportJob, VectorRequest,
};
use pp_hj::masters::kernel::{KernelSettings, KernelTransport};
use pp_hj::masters::release::grid_point;
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::progress::{Kept, Monitor, SetupKind, SetupRecord, Stage};
use pp_hj::qcd::{QcdOptions, QcdOutput};
use pp_hj::symbolica::domains::float::{Complex, Float, RealLike};
use pp_hj::symbolica::domains::rational::Rational;
use pp_hj::{Error, Result};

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

fn shipped() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd")
}

/// An engine of its own over the shipped subset, as a calculator has one, with `transport`.
fn engine(transport: Arc<dyn MasterTransport>, budget: TransportBudget) -> MasterEngine {
    MasterEngine::new(
        EngineOptions {
            directories: vec![shipped()],
            budget,
            ..EngineOptions::default()
        },
        transport,
    )
}

/// A kernel transport whose kernels would be built on `workers` threads.
fn kernel(workers: usize) -> Arc<dyn MasterTransport> {
    Arc::new(KernelTransport::new(KernelSettings {
        workers,
        ..KernelSettings::default()
    }))
}

/// The masters of `system` at the top mass at `sqrt(s)` GeV, angle index 6. The shipped
/// subset has nodes at 999, 1002 and 1005 GeV there: 1000, 1001 and 1003 GeV are transported.
fn request(system: System, sqrt_s: u32) -> VectorRequest {
    VectorRequest {
        system,
        mass: Mass::Top,
        point: grid_point(Mass::Top, sqrt_s, 6),
    }
}

fn loops(system: System) -> u8 {
    if system == System::TwoLoop { 2 } else { 1 }
}

/// The set-up stages of `kind` for `system` among `records`.
fn stages(records: &[SetupRecord], kind: SetupKind, system: System) -> Vec<SetupRecord> {
    records.iter().filter(|record| record.setup.kind == kind && record.setup.loops == loops(system)).cloned().collect()
}

/// The transport kernels of `system` that this process has built, as its log has them.
fn kernels(system: System) -> Vec<SetupRecord> {
    stages(&pp_hj::progress::setup_log(), SetupKind::TransportKernel, system)
}

/// Whether two vectors are the same bit for bit: every coefficient of every master, and its
/// error.
fn same_bits(a: &MasterVector, b: &MasterVector) -> bool {
    a.vector.values == b.vector.values
        && a.vector.errors.len() == b.vector.errors.len()
        && a.vector.errors.iter().flatten().zip(b.vector.errors.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits())
}

/// Run `calls` at the same time, each on a thread of its own, with a licence; one after the
/// other without one (the calling thread owns Symbolica then).
fn at_once<R: Send>(calls: Vec<Box<dyn FnOnce() -> R + Send + '_>>) -> Vec<R> {
    if !pp_hj::symbolic_guard::is_licensed() {
        return calls.into_iter().map(|call| call()).collect();
    }
    let barrier = Barrier::new(calls.len());
    std::thread::scope(|scope| {
        let handles: Vec<_> = calls
            .into_iter()
            .map(|call| {
                let barrier = &barrier;
                scope.spawn(move || {
                    barrier.wait();
                    call()
                })
            })
            .collect();
        handles.into_iter().map(|handle| handle.join().expect("a thread of the test")).collect()
    })
}

/// Cancel `monitor` once it has shown the construction of a transport kernel for `after`
/// (a thread of its own: the construction does not come back to the caller meanwhile).
/// Gives up after five minutes.
fn cancel_during_the_construction(monitor: &Monitor, after: Duration) -> std::thread::JoinHandle<bool> {
    let monitor = monitor.clone();
    std::thread::spawn(move || {
        let end = Instant::now() + Duration::from_secs(300);
        while Instant::now() < end {
            let now = monitor.snapshot();
            if now.finished() {
                return false;
            }
            if now.stage == Stage::Setup && now.detail.contains("transport kernel") {
                std::thread::sleep(after);
                monitor.cancel();
                return true;
            }
            std::thread::sleep(Duration::from_millis(5));
        }
        false
    })
}

/// The steps that every system takes with engines of their own (one per "calculator"):
/// a cancelled first construction, two transports at once, a transport made later. Returns
/// the vector at 1001 GeV that the later transport computed.
///
/// `during`: cancel the first construction while it runs, after this long (a construction
/// that takes seconds); `None`: when it is announced, before it starts.
fn one_kernel_for_every_transport(system: System, during: Option<Duration>) -> Arc<MasterVector> {
    let budget = TransportBudget::default();
    assert!(kernels(system).is_empty(), "this test must be the first of its process to need the kernel of {system}");
    if let Some(directory) = pp_hj::ew::projection::evaluator_cache_dir() {
        let _ = std::fs::remove_file(pp_hj::masters::kernel_file::file(&directory, system));
    }

    // -- a first construction that is cancelled ------------------------------------------------
    let first = engine(kernel(1), budget);
    let monitor = Monitor::new();
    let cancelled = match during {
        Some(after) => {
            let watcher = cancel_during_the_construction(&monitor, after);
            let result = monitor.run(|| first.vector(&request(system, 1001)));
            assert!(watcher.join().expect("the watcher"), "the construction was never announced");
            result
        }
        None => {
            // the display of the announcement cancels: the construction is not started
            monitor.poll_on_this_thread(Duration::from_secs(3600), |snapshot| {
                snapshot.stage == Stage::Setup && snapshot.detail.contains("transport kernel")
            });
            let result = monitor.run(|| first.vector(&request(system, 1001)));
            monitor.clear_poll();
            result
        }
    };
    let message = match cancelled {
        Err(Error::Cancelled(message)) => message,
        Err(other) => panic!("{system}: the cancelled call failed otherwise: {other}"),
        Ok(vector) => panic!("{system}: the cancelled call returned a vector ({:?})", vector.origin),
    };
    println!("{system}: the first construction was cancelled: {message}");
    if during.is_some() {
        assert!(message.contains("the construction of the") && message.contains("transport kernel was cancelled"), "{message}");
    }
    assert!(kernels(system).is_empty() && monitor.snapshot().setups.is_empty(), "a cancelled construction is not recorded");

    // -- two transports of their own at once: one kernel between them -------------------------
    type Call = Box<dyn FnOnce() -> (Result<Arc<MasterVector>>, Vec<SetupRecord>, f64) + Send>;
    let clock = Instant::now();
    let mut calls: Vec<Call> = [(1001, 2), (1003, 4)]
        .into_iter()
        .map(|(sqrt_s, workers)| {
            Box::new(move || {
                let engine = engine(kernel(workers), budget);
                let monitor = Monitor::new();
                let clock = Instant::now();
                let vector = monitor.run(|| engine.vector(&request(system, sqrt_s)));
                (vector, monitor.snapshot().setups, clock.elapsed().as_secs_f64())
            }) as Call
        })
        .collect();
    // A third transport, of another calculator again, asks half a second later, while the
    // kernel is being built, and is cancelled a second after that: it must stop waiting then,
    // and the construction goes on for the others. (Where the construction takes seconds, and
    // with a licence: without one the calls run one after the other.)
    let waits = during.is_some() && pp_hj::symbolic_guard::is_licensed();
    if waits {
        calls.push(Box::new(move || {
            std::thread::sleep(Duration::from_millis(500));
            let engine = engine(kernel(8), budget);
            let monitor = Monitor::new();
            let canceller = {
                let monitor = monitor.clone();
                std::thread::spawn(move || {
                    std::thread::sleep(Duration::from_secs(1));
                    monitor.cancel();
                })
            };
            let clock = Instant::now();
            let vector = monitor.run(|| engine.vector(&request(system, 1000)));
            let took = clock.elapsed().as_secs_f64();
            canceller.join().expect("the canceller");
            (vector, monitor.snapshot().setups, took)
        }));
    }
    let mut results = at_once(calls);
    if waits {
        let (vector, setups, took) = results.pop().expect("the call that waited");
        match vector {
            Err(Error::Cancelled(message)) => println!("{system}: a call that waited for the kernel was cancelled after {took:.2} s: {message}"),
            Err(other) => panic!("{system}: the call that waited failed otherwise: {other}"),
            Ok(vector) => panic!("{system}: the call that waited returned a vector after {took:.2} s ({:?})", vector.origin),
        }
        assert!(setups.is_empty(), "{setups:?}");
        let shortest = results.iter().map(|(_, _, seconds)| *seconds).fold(f64::INFINITY, f64::min);
        assert!(took < 5.0 && took + 0.5 < shortest, "{system}: the cancelled call waited {took:.2} s; the others took {shortest:.2} s and more");
    }
    let (mut vectors, mut built, mut seconds) = (Vec::new(), Vec::new(), Vec::new());
    for (vector, setups, took) in results {
        vectors.push(vector.expect("a transported vector"));
        built.extend(stages(&setups, SetupKind::TransportKernel, system));
        seconds.push(took);
    }
    assert!(vectors.iter().all(|vector| vector.origin.is_transported()));
    assert_eq!(built.len(), 1, "{system}: two transports at once built {} kernels: {built:?}", built.len());
    assert_eq!(kernels(system), built, "the log of the process has the kernel once");
    let record = &built[0];
    // built once per process, its exact data kept in the evaluator cache for later processes
    assert!(matches!(record.setup.kept, Kept::Machine | Kept::Process), "{record}");
    assert!(record.setup.done.starts_with(&format!("built the {}-loop transport kernel on ", if system == System::TwoLoop { "two" } else { "one" })));
    assert!(!record.setup.done.contains("calculator") && record.to_string().ends_with(&format!("({})", record.setup.kept.once())), "{record}");
    println!(
        "{system}: two transports at once took {:.2} s and {:.2} s ({:.2} s together); one of them {record}",
        seconds[0],
        seconds[1],
        clock.elapsed().as_secs_f64()
    );

    // -- a transport made later: nothing is built, and the bits are the same ------------------
    let later = engine(kernel(1), budget);
    let monitor = Monitor::new();
    let clock = Instant::now();
    let again = monitor.run(|| later.vector(&request(system, 1001))).expect("the vector of a later transport");
    println!("{system}: a transport made later took {:.2} s", clock.elapsed().as_secs_f64());
    assert!(again.origin.is_transported(), "{:?}", again.origin);
    assert!(monitor.snapshot().setups.is_empty(), "{:?}", monitor.snapshot().setups);
    assert_eq!(kernels(system).len(), 1);
    assert!(same_bits(&again, &vectors[0]), "{system}: a transport that found the kernel built returns other bits than the one that built it");
    // the cancelled calculator is usable, and has the same bits too
    let after = first.vector(&request(system, 1001)).expect("the vector of the transport whose construction was cancelled");
    assert!(same_bits(&after, &again));
    assert_eq!(kernels(system).len(), 1);
    again
}

/// `(s, t)` in GeV^2 of `sqrt(s)` GeV at angle index 6 (`z = 403/1400`), in binary64.
fn point(sqrt_s: f64) -> (f64, f64) {
    let s = sqrt_s * sqrt_s;
    (s, -(403.0 / 1400.0) * (s - 15625.0))
}

/// A calculator over the shipped subset with `threads` threads.
fn calculator(options: QcdOptions, threads: usize) -> Calculator {
    Calculator::builder().qcd_bank(shipped()).qcd_options(options).threads(threads).build().expect("a calculator")
}

/// `term` at 1001 GeV with a calculator, under a monitor: the value, and the set-up stages
/// the call finished.
fn evaluated(calculator: &Calculator, term: &str, monitor: &Monitor) -> Result<(f64, Vec<SetupRecord>)> {
    let terms = [NamedTerm::parse(term)?];
    let (s, t) = point(1001.0);
    let points = calculator.invariants(vec![s], vec![t])?;
    let values = monitor.run(|| calculator.evaluate(&terms, &points, AlphaS::Reference, HelicitySelection::Summed))?;
    Ok((values[0][0], monitor.snapshot().setups))
}

/// The steps of the one-loop system, taken once in this process.
fn one_loop_steps() {
    static TAKEN: OnceLock<()> = OnceLock::new();
    TAKEN.get_or_init(|| {
        let system = System::OneLoop;
        let transported = one_kernel_for_every_transport(system, None);

        // -- two calculators at a point off the nodes ------------------------------------------
        // the one-loop amplitude beyond eps^0 needs the one-loop masters, here transported
        let options = QcdOptions {
            output: QcdOutput::parse("orders:1,0").unwrap(),
            ..QcdOptions::default()
        };
        let (first, second) = (calculator(options.clone(), 1), calculator(options, 3));
        let (value, setups) = evaluated(&first, "|top|^2", &Monitor::new()).expect("the first calculator");
        let (other, other_setups) = evaluated(&second, "|top|^2", &Monitor::new()).expect("the second calculator");
        assert!(value.is_finite() && value != 0.0);
        assert_eq!(value.to_bits(), other.to_bits(), "{value:e} and {other:e}");
        for setups in [&setups, &other_setups] {
            assert!(stages(setups, SetupKind::TransportKernel, system).is_empty(), "a calculator built a kernel again: {setups:?}");
        }
        assert_eq!(kernels(system).len(), 1, "{:?}", kernels(system));

        // -- the general route: its equations once, its error-carrying kernel not at all -------
        let general = || -> Arc<dyn MasterTransport> { Arc::new(GeneralRouteTransport::new()) };
        let routes = || stages(&pp_hj::progress::setup_log(), SetupKind::GeneralRoute, system);
        assert!(routes().is_empty());
        let budget = TransportBudget::general_route();
        let monitor = Monitor::new();
        let by_route = monitor.run(|| engine(general(), budget).vector(&request(system, 1001))).expect("the general route");
        let prepared = monitor.snapshot().setups;
        assert_eq!(prepared.len(), 1, "{prepared:?}");
        assert_eq!(prepared[0].setup.done, "prepared the one-loop differential equations for the general route at the top mass");
        assert_eq!((prepared[0].setup.kind, prepared[0].setup.kept, prepared[0].setup.subject.as_str()), (SetupKind::GeneralRoute, Kept::Process, "top mass"));
        let monitor = Monitor::new();
        let again = monitor.run(|| engine(general(), budget).vector(&request(system, 1001))).expect("the general route, again");
        assert!(monitor.snapshot().setups.is_empty(), "{:?}", monitor.snapshot().setups);
        assert_eq!((routes().len(), kernels(system).len()), (1, 1));
        assert!(same_bits(&by_route, &again));
        // the two transports agree within their estimates (the general route is the check of the kernel)
        for (i, (a, b)) in by_route.vector.values.iter().zip(&transported.vector.values).enumerate() {
            for k in 0..6 {
                let distance = (a[k].re.clone() - &b[k].re).to_f64().hypot((a[k].im.clone() - &b[k].im).to_f64());
                let estimate = by_route.vector.errors[i][k] + transported.vector.errors[i][k];
                assert!(distance <= estimate, "master {i} eps^{k}: {distance:e} > {estimate:e}");
            }
        }

        // -- a route at a mass ratio that is not the grid's stays with its transport -----------
        // (no bank holds such a source: a caller of the transport's own gives one; the
        // equations are linear, so any values are a boundary)
        let shift = Rational::from((1, 1000));
        let moved = |sqrt_s: u32| {
            let p = grid_point(Mass::Top, sqrt_s, 6);
            [&p[0] + &shift, p[1].clone(), p[2].clone()]
        };
        let (start, end) = (moved(999), moved(1001));
        let values: Vec<Vec<Complex<Float>>> = (0..6)
            .map(|k| (0..system.dimension()).map(|i| Complex::new(Float::with_val(200, (i + k + 1) as f64 / 16.0), Float::with_val(200, 0.25))).collect())
            .collect();
        let errors = vec![vec![0.0; system.dimension()]; 6];
        let job = TransportJob {
            system,
            mass: Mass::Top,
            start: &start,
            values: &values,
            errors: &errors,
            path: std::slice::from_ref(&end),
            imaginary: &[],
            budget,
            target: 1e-16,
        };
        let own = GeneralRouteTransport::new();
        for expected in [1, 0] {
            let monitor = Monitor::new();
            monitor.run(|| own.transport(&job)).expect("a transport at another mass ratio");
            let prepared = monitor.snapshot().setups;
            assert_eq!(prepared.len(), expected, "{prepared:?}");
            if let Some(record) = prepared.first() {
                assert_eq!(record.setup.done, "prepared the one-loop differential equations of this calculator for the general route at a mass ratio of its own");
                assert_eq!((record.setup.kept, record.setup.subject.as_str()), (Kept::Calculator, "another mass"));
            }
        }
        // another transport has no such route: it prepares its own
        let monitor = Monitor::new();
        monitor.run(|| GeneralRouteTransport::new().transport(&job)).expect("the same with another transport");
        assert_eq!(monitor.snapshot().setups.len(), 1);
        assert_eq!(routes().iter().filter(|record| record.setup.kept == Kept::Process).count(), 1);
    });
}

#[test]
fn one_loop_kernel_and_route_are_built_once_for_every_transport() {
    symbolic(one_loop_steps);
}

#[test]
#[ignore = "slow: builds the two-loop kernel and compiles the two-loop coefficient functions of g g > H g, run with --include-ignored in a release build"]
fn two_loop_kernel_is_built_once_for_every_calculator() {
    symbolic(|| {
        // the calculators below need the one-loop kernel too
        one_loop_steps();
        let system = System::TwoLoop;
        // engines of their own; the first construction is cancelled two seconds into it
        one_kernel_for_every_transport(system, Some(Duration::from_secs(2)));
        let built = kernels(system);

        // -- calculators: the owner's case ------------------------------------------------------
        // a new calculator for every evaluation of a two-loop point off the nodes, with other
        // threads and options each time
        let term = "2Re(ytqcd top*)";
        let mut values = Vec::new();
        for (threads, nf) in [(1, 5), (4, 5), (2, 5), (1, 4)] {
            let options = QcdOptions { nf, ..QcdOptions::default() };
            let monitor = Monitor::new();
            let clock = Instant::now();
            let (value, setups) = evaluated(&calculator(options, threads), term, &monitor).expect("a two-loop point off the nodes");
            println!(
                "a new calculator (threads {threads}, nf {nf}): {term} = {value:e} in {:.2} s; set-up: {:?}",
                clock.elapsed().as_secs_f64(),
                setups.iter().map(ToString::to_string).collect::<Vec<_>>()
            );
            assert!(value.is_finite() && value != 0.0);
            assert!(!setups.iter().any(|record| record.setup.kind == SetupKind::TransportKernel), "a calculator built a kernel again: {setups:?}");
            if nf == 5 {
                values.push(value);
            }
        }
        // the same options: the same bits, whatever the threads of the calculator
        assert!(values.iter().all(|value| value.to_bits() == values[0].to_bits()), "{values:?}");
        assert_eq!(kernels(system), built, "the two-loop kernel was built once in this process");
        assert_eq!((built.len(), kernels(System::OneLoop).len()), (1, 1));
    });
}
