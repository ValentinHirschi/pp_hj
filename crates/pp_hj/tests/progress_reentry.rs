//! A progress display that computes ([`pp_hj::progress::Monitor::poll_on_this_thread`]: the
//! display of a call that runs on the calling thread, as without a Symbolica licence and in
//! the WebAssembly build) must not wait for the call that invoked it.
//!
//! A set-up stage is announced to the display at once, before the thread goes silent for the
//! construction. The announcement must come before pp_hj takes what the construction fills:
//! the once-only slot of the compiled QCD coefficients and the slot of a transport kernel
//! (both process-wide, so a display that evaluates with another calculator needs them too).
//! A display called from inside either would wait for itself for ever.
//!
//! Every body runs on a thread of its own with a hard time limit, so a wait that never ends
//! fails the test instead of stopping the suite. The tests run one after the other: without
//! a licence Symbolica belongs to one thread at a time.

use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::time::Duration;

use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;
use pp_hj::masters::engine::{EngineOptions, MasterEngine, VectorOrigin, VectorRequest};
use pp_hj::masters::kernel::KernelTransport;
use pp_hj::masters::release::grid_point;
use pp_hj::progress::{Monitor, SetupKind, Stage};
use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude};

/// What a body may take: each does seconds of work (a one-loop coefficient set, a one-loop
/// kernel and two transports); the limit is for a loaded machine.
const LIMIT: Duration = Duration::from_secs(240);

static ONE_AT_A_TIME: Mutex<()> = Mutex::new(());

/// Run `body` on a thread of its own and wait at most [`LIMIT`] for it.
fn within_the_limit<R: Send + 'static>(what: &str, body: impl FnOnce() -> R + Send + 'static) -> R {
    let _one = ONE_AT_A_TIME.lock().unwrap_or_else(|e| e.into_inner());
    let (sender, receiver) = mpsc::channel();
    let thread = std::thread::Builder::new()
        .name("reentry".into())
        .spawn(move || {
            let _ = sender.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(body)));
        })
        .expect("a thread");
    match receiver.recv_timeout(LIMIT) {
        Ok(Ok(value)) => {
            thread.join().expect("the thread of the body");
            value
        }
        Ok(Err(panic)) => std::panic::resume_unwind(panic),
        Err(_) => panic!("{what}: no result after {} s: the call waits for itself", LIMIT.as_secs()),
    }
}

#[test]
fn a_display_that_needs_the_coefficients_being_announced_gets_them() {
    let entered = within_the_limit("the coefficients from inside their announcement", || {
        let monitor = Monitor::new();
        let entered = Arc::new(AtomicUsize::new(0));
        let seen = entered.clone();
        // an interval that does not pass during the test: only the announcement polls
        monitor.poll_on_this_thread(Duration::from_secs(3600), move |snapshot| {
            if snapshot.stage == Stage::Setup && snapshot.detail.contains("coefficient functions of g g > H g") {
                seen.fetch_add(1, Ordering::SeqCst);
                // what a display that evaluates a point with any calculator of the process
                // does: the slot is process-wide
                CompiledAmplitude::shared(AmplitudeSet::Gghg, 1).expect("the coefficients, from inside the display");
            }
            false
        });
        let outer = monitor.run(|| CompiledAmplitude::shared(AmplitudeSet::Gghg, 1)).expect("the coefficients");
        // one set for the process: the call uses what its display built
        let again = CompiledAmplitude::shared(AmplitudeSet::Gghg, 1).expect("the coefficients, again");
        assert!(Arc::ptr_eq(&outer, &again));
        // the stage is recorded once, by the call that built the set (the display's, which
        // ran without a monitor), not by the call that found it built
        assert!(monitor.snapshot().setups.is_empty(), "{:?}", monitor.snapshot().setups);
        let logged = pp_hj::progress::setup_log()
            .into_iter()
            .filter(|record| record.setup.kind == SetupKind::Coefficients && record.setup.loops == 1 && record.setup.subject == "g g > H g")
            .count();
        assert_eq!(logged, 1, "{:?}", pp_hj::progress::setup_log());
        entered.load(Ordering::SeqCst)
    });
    assert_eq!(entered, 1, "the display saw the set-up stage once");
}

#[test]
fn a_cancellation_at_the_announcement_stops_the_call_before_it_compiles() {
    let result = within_the_limit("a cancellation at the announcement of the coefficients", || {
        let monitor = Monitor::new();
        monitor.poll_on_this_thread(Duration::from_secs(3600), |snapshot| snapshot.stage == Stage::Setup);
        monitor.run(|| CompiledAmplitude::shared(AmplitudeSet::Qqhg1, 1)).map(|_| ())
    });
    assert!(matches!(result, Err(pp_hj::Error::Cancelled(_))), "{result:?}");
    // nothing was remembered: the next call builds the set
    within_the_limit("the coefficients after a cancelled call", || {
        CompiledAmplitude::shared(AmplitudeSet::Qqhg1, 1).map(|_| ()).expect("the coefficients after a cancelled call");
    });
}

#[test]
fn a_display_that_asks_a_transport_while_the_kernel_is_announced_gets_its_point() {
    let (entered, outer, inner, other) = within_the_limit("a transport from inside the announcement of its kernel", || {
        let shipped = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd");
        // an engine with a transport of its own, as every calculator has one
        let an_engine = || {
            Arc::new(MasterEngine::new(
                EngineOptions {
                    directories: vec![shipped.clone()],
                    ..EngineOptions::default()
                },
                Arc::new(KernelTransport::default()),
            ))
        };
        let (engine, another) = (an_engine(), an_engine());
        let request = |sqrt_s: u32| VectorRequest {
            system: System::OneLoop,
            mass: Mass::Top,
            point: grid_point(Mass::Top, sqrt_s, 6),
        };
        let monitor = Monitor::new();
        let entered = Arc::new(AtomicUsize::new(0));
        let inner = Arc::new(Mutex::new(Vec::new()));
        {
            let (engine, entered, inner) = (engine.clone(), entered.clone(), inner.clone());
            let other = request(1003);
            monitor.poll_on_this_thread(Duration::from_secs(3600), move |snapshot| {
                if snapshot.stage == Stage::Setup && snapshot.detail.contains("transport kernel") {
                    entered.fetch_add(1, Ordering::SeqCst);
                    // another point of the same engine: the same transport, the same kernel
                    let vector = engine.vector(&other).expect("the other point, from inside the display");
                    inner.lock().unwrap().push(vector.origin.clone());
                    // and a point of another engine, as a display that evaluates with another
                    // calculator asks for it: a transport of its own, and the kernel of the
                    // process, whose slot the call that reports here is about to take
                    let vector = another.vector(&other).expect("a point of another engine, from inside the display");
                    inner.lock().unwrap().push(vector.origin.clone());
                }
                false
            });
        }
        let outer = monitor.run(|| engine.vector(&request(1001))).expect("the point").origin.clone();
        // the call found the kernel that its display's call built: no stage of its own
        assert!(monitor.snapshot().setups.is_empty(), "{:?}", monitor.snapshot().setups);
        let mut inner = std::mem::take(&mut *inner.lock().unwrap());
        let other = inner.pop();
        (entered.load(Ordering::SeqCst), outer, inner.pop(), other)
    });
    assert_eq!(entered, 1, "the display saw the construction of the kernel once");
    assert!(matches!(outer, VectorOrigin::Transported { .. }), "{outer:?}");
    assert!(matches!(inner, Some(VectorOrigin::Transported { .. })), "{inner:?}");
    assert!(matches!(other, Some(VectorOrigin::Transported { .. })), "{other:?}");
    // one kernel was built for the three transports of the two engines, and the log says so once
    let kernels = pp_hj::progress::setup_log()
        .into_iter()
        .filter(|record| record.setup.kind == SetupKind::TransportKernel && record.setup.loops == 1)
        .count();
    assert_eq!(kernels, 1, "{:?}", pp_hj::progress::setup_log());
}
