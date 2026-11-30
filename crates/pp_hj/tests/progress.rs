//! Live progress and cancellation ([`pp_hj::progress`]): a long batch cancelled from
//! another thread stops within a bound and returns `Error::Cancelled`, the calculator
//! stays usable and a following call returns exactly what an uninterrupted calculator
//! returns; the counters only grow and reach their totals.
//!
//! The QCD tests use the shipped subset of the QCD banks (`data/cache/qcd`), from which the
//! points below are a few Taylor charts away; the two calculators of a test share one
//! transport (one kernel build) but not their caches.

use std::path::PathBuf;
use std::sync::mpsc;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};

use pp_hj::calculator::{Calculator, NamedTerm};
use pp_hj::masters::engine::{EngineOptions, MasterTransport, QcdTransport, RegionPolicy};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::progress::{Monitor, Snapshot, Stage};
use pp_hj::qcd::grid_provider::{GridProvider, GridProviderOptions};
use pp_hj::qcd::{RenormalisationScale, Subprocess};
use pp_hj::Error;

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

const MH2: f64 = 15625.0;

fn shipped() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd")
}

/// One kernel transport for the whole binary (its kernels are built once); the
/// calculators keep their own caches.
fn transport() -> Arc<dyn MasterTransport> {
    static TRANSPORT: OnceLock<Arc<dyn MasterTransport>> = OnceLock::new();
    TRANSPORT.get_or_init(|| QcdTransport::Kernel.build_with_workers(4)).clone()
}

/// A calculator over the shipped subset only, at the grid masses.
fn calculator() -> Calculator {
    let provider = GridProvider::with_transport(
        GridProviderOptions {
            engine: EngineOptions {
                directories: vec![shipped()],
                region: RegionPolicy::Anywhere,
                ..EngineOptions::default()
            },
            threads: Some(2),
            ..GridProviderOptions::default()
        },
        transport(),
    );
    Calculator::builder().qcd_two_loop(Arc::new(provider)).threads(2).build().unwrap()
}

/// Points `(sqrt(s), z)` as invariants of `calculator`.
fn points(calculator: &Calculator, at: &[(f64, f64)]) -> pp_hj::calculator::Points {
    let s: Vec<f64> = at.iter().map(|(r, _)| r * r).collect();
    let t: Vec<f64> = at.iter().zip(&s).map(|((_, z), s)| -z * (s - MH2)).collect();
    calculator.invariants(s, t).unwrap()
}

fn evaluate(calculator: &Calculator, term: &str, at: &[(f64, f64)]) -> pp_hj::Result<Vec<Vec<f64>>> {
    calculator.evaluate_subprocess(
        Subprocess::GgHg,
        &[NamedTerm::parse(term).unwrap()],
        &points(calculator, at),
        AlphaS::Reference,
        RenormalisationScale::Reference,
        HelicitySelection::Summed,
    )
}

/// Sample a monitor every 10 ms on another thread until `done`; returns the samples.
fn sampler(monitor: &Monitor) -> (std::thread::JoinHandle<Vec<Snapshot>>, mpsc::Sender<()>) {
    let watched = monitor.clone();
    let (stop, stopped) = mpsc::channel::<()>();
    let handle = std::thread::spawn(move || {
        let mut samples = Vec::new();
        loop {
            samples.push(watched.snapshot());
            match stopped.recv_timeout(Duration::from_millis(10)) {
                Err(mpsc::RecvTimeoutError::Timeout) => {}
                _ => break,
            }
        }
        samples.push(watched.snapshot());
        samples
    });
    (handle, stop)
}

fn assert_monotone(samples: &[Snapshot]) {
    for pair in samples.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        for (name, x, y) in [
            ("points_done", a.points_done, b.points_done),
            ("points_total", a.points_total, b.points_total),
            ("transports_done", a.transports_done, b.transports_done),
            ("transports_planned", a.transports_planned, b.transports_planned),
            ("charts", a.charts, b.charts),
        ] {
            assert!(x <= y, "{name} went down: {x} -> {y}");
        }
        assert!(a.points_done <= a.points_total.max(b.points_total));
        assert!(a.transports_done <= a.transports_planned.max(b.transports_planned));
    }
}

/// The two-loop top transports from the shipped subset to these points take a few charts
/// each (the nearest records are at 999-1005 GeV and 2001-2004 GeV).
const FAR: [(f64, f64); 6] = [(1180.0, 0.36), (1240.0, 0.39), (1310.0, 0.33), (1370.0, 0.41), (1430.0, 0.37), (1490.0, 0.34)];

#[test]
fn a_qcd_batch_cancelled_from_another_thread_stops_within_a_chart() {
    symbolic(|| {
        let term = "2Re(ytqcd top*)";
        let reference_points = &FAR[..2];
        // the uninterrupted reference, from its own calculator (and caches)
        let reference = evaluate(&calculator(), term, reference_points).unwrap();
        let calculator = calculator();
        let monitor = Monitor::new();
        // cancel inside the two-loop transports: a second into the batch (its one-loop
        // transports take milliseconds, a two-loop one from these records several charts
        // of 0.3-1.5 s)
        let canceller = {
            let monitor = monitor.clone();
            std::thread::spawn(move || {
                let start = Instant::now();
                loop {
                    let now = monitor.snapshot();
                    let running = now.stage == Stage::Transports && now.charts >= 2 && now.elapsed >= 1.0;
                    if running || start.elapsed() > Duration::from_secs(600) {
                        break;
                    }
                    std::thread::sleep(Duration::from_millis(5));
                }
                monitor.cancel();
                (Instant::now(), monitor.snapshot())
            })
        };
        let (samples, stop) = sampler(&monitor);
        let result = monitor.run(|| evaluate(&calculator, term, &FAR));
        let returned = Instant::now();
        let (cancelled_at, at_cancel) = canceller.join().unwrap();
        stop.send(()).ok();
        let samples = samples.join().unwrap();
        assert!(matches!(result, Err(Error::Cancelled(_))), "{result:?}");
        let delay = returned.saturating_duration_since(cancelled_at);
        println!("cancelled at {at_cancel}; returned {delay:?} later");
        assert!(delay < Duration::from_secs(5), "the batch stopped {delay:?} after the cancellation");
        let last = monitor.snapshot();
        assert!(last.cancelled && last.finished());
        assert!(last.transports_done < last.transports_planned, "{last}");
        assert_monotone(&samples);
        // the calculator is usable, and a cancelled transport was not remembered as a failure
        let again = evaluate(&calculator, term, reference_points).unwrap();
        assert_eq!(again, reference, "the call after the cancellation differs from an uninterrupted one");
    });
}

#[test]
fn progress_counters_are_monotone_and_reach_their_totals() {
    symbolic(|| {
        let calculator = calculator();
        let monitor = Monitor::new();
        let (samples, stop) = sampler(&monitor);
        // next to the validation nodes: one or two charts per two-loop transport
        let at = [(1000.6, 0.3012), (1003.4, 0.296)];
        let values = monitor.run(|| evaluate(&calculator, "2Re(ytqcd top*)", &at)).unwrap();
        stop.send(()).ok();
        let samples = samples.join().unwrap();
        assert!(values[0].iter().all(|v| v.is_finite()));
        assert_monotone(&samples);
        let last = monitor.snapshot();
        println!("{last}");
        assert_eq!(last.stage, Stage::Finished);
        assert!(!last.cancelled);
        assert!(last.transports_planned > 0 && last.transports_done == last.transports_planned, "{last}");
        assert!(last.charts > 0, "{last}");
        assert!(last.points_total > 0 && last.points_done == last.points_total, "{last}");
        assert_eq!(last.fraction(), Some(1.0));
        assert!(samples.iter().any(|s| s.stage == Stage::Transports || s.stage == Stage::Setup));
        // a repeat is served from the caches: nothing to transport, every point done
        let monitor = Monitor::new();
        monitor.run(|| evaluate(&calculator, "2Re(ytqcd top*)", &at)).unwrap();
        let repeat = monitor.snapshot();
        assert_eq!((repeat.transports_planned, repeat.charts), (0, 0), "{repeat}");
        assert_eq!(repeat.points_done, repeat.points_total);
    });
}

#[test]
fn an_electroweak_batch_stops_between_points_and_the_calculator_stays_usable() {
    symbolic(|| {
        let build = || Calculator::builder().threads(2).build().unwrap();
        let terms = [NamedTerm::parse("2Re(EW HEFT*)").unwrap()];
        // a bulk batch: about a third of a second per point and boson
        let n = 120;
        let s: Vec<f64> = (0..n).map(|i| (400.0 + 7.0 * i as f64).powi(2)).collect();
        let t: Vec<f64> = s.iter().enumerate().map(|(i, s)| -(0.25 + 0.004 * i as f64) * (s - MH2)).collect();
        let calculator = build();
        let few = calculator.invariants(s[..3].to_vec(), t[..3].to_vec()).unwrap();
        let reference = build().evaluate(&terms, &few, AlphaS::Reference, HelicitySelection::Summed).unwrap();
        let all = calculator.invariants(s.clone(), t.clone()).unwrap();
        let monitor = Monitor::new();
        let canceller = {
            let monitor = monitor.clone();
            std::thread::spawn(move || {
                let start = Instant::now();
                while monitor.snapshot().points_done < 6 && start.elapsed() < Duration::from_secs(600) {
                    std::thread::sleep(Duration::from_millis(5));
                }
                monitor.cancel();
                Instant::now()
            })
        };
        let result = monitor.run(|| calculator.evaluate(&terms, &all, AlphaS::Reference, HelicitySelection::Summed));
        let returned = Instant::now();
        let cancelled_at = canceller.join().unwrap();
        assert!(matches!(result, Err(Error::Cancelled(_))), "{result:?}");
        let delay = returned.saturating_duration_since(cancelled_at);
        let last = monitor.snapshot();
        println!("{last}; returned {delay:?} after the cancellation");
        assert!(delay < Duration::from_secs(10), "the batch stopped {delay:?} after the cancellation");
        assert!(last.points_done < last.points_total, "{last}");
        assert_eq!(last.stage, Stage::Finished);
        let again = calculator.evaluate(&terms, &few, AlphaS::Reference, HelicitySelection::Summed).unwrap();
        assert_eq!(again, reference);
    });
}

#[test]
fn a_cancelled_monitor_stops_every_call_until_it_is_reset() {
    symbolic(|| {
        let calculator = Calculator::new().unwrap();
        let points = calculator.invariants(vec![1.0e6], vec![-3.0e5]).unwrap();
        let terms = [NamedTerm::parse("|top|^2").unwrap()];
        let monitor = Monitor::new();
        monitor.cancel();
        let result = monitor.run(|| calculator.evaluate(&terms, &points, AlphaS::Reference, HelicitySelection::Summed));
        assert!(matches!(result, Err(Error::Cancelled(_))));
        monitor.reset();
        let values = monitor
            .run(|| calculator.evaluate(&terms, &points, AlphaS::Reference, HelicitySelection::Summed))
            .unwrap();
        assert!(values[0][0] > 0.0);
        // without a monitor nothing is counted and nothing can be cancelled
        assert!(pp_hj::progress::current().is_none());
        assert!(pp_hj::progress::check().is_ok());
    });
}
