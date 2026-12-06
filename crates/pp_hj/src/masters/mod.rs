//! Master integrals of the pure-QCD amplitudes with exact top- and bottom-mass dependence
//! (the one- and two-loop bases of the `linlo_pp_hj` plugin, arXiv:2206.10490).
//!
//! * [`systems`]: the differential-equation systems of the one-loop (14 masters) and
//!   two-loop (447 masters) bases as exact data (`data/qcd/systems`), their fingerprints,
//!   the RustFlow systems built from them, and the integrability and weight checks.
//! * [`grid`]: a reader of the plugin's boundary-grid record files.
//! * [`banks`]: the conversion of the grid into schema-v2 point banks
//!   ([`crate::cache::v2`]), with the accuracy assigned to its values.
//! * [`release`]: release assets, manifest and checksums, and the shipped test subset.
//! * [`singular`]: the singular set of each system (the factors of the matrices'
//!   denominators and of the radicands), the cells of points, the exact test of a straight
//!   segment, and the choice of transport sources in a bank.
//! * [`kernel`]: straight-segment transports with RustFlow's single-pass kernel for general
//!   algebraic systems (the default transport), with the source's errors carried along.
//! * [`kernel_file`]: the exact data of a kernel in the evaluator cache, which later
//!   processes read instead of building the kernel.
//! * [`transport`]: straight-segment transports with RustFlow's general route (for
//!   validation).
//! * [`grow`]: transported vectors kept as records of the grid's grown layer (growth during
//!   runs, [`crate::grids`]).
//! * [`engine`]: the DiffExp vectors at any physical point and loop mass: bank nodes, or
//!   transports from the nearest admissible record behind the [`engine::MasterTransport`]
//!   trait (the kernel, or the general route), with error estimates per coefficient.
//!
//! The coordinates of both systems are `pp4 = mH^2/m^2`, `s` and `t` in units of the loop
//! mass squared, so one system serves the top and the bottom loop.

pub mod banks;
pub mod engine;
pub mod grid;
pub mod grow;
pub mod kernel;
pub mod kernel_file;
pub mod release;
pub mod singular;
pub mod systems;
pub mod transport;

pub use systems::{ParsedSystem, System, SystemDocument};

/// Run test bodies that use Symbolica on one shared thread when there is no licence (an
/// unlicensed Symbolica allows one thread per user), as the integration tests do.
#[cfg(test)]
pub(crate) mod test_support {
    use std::sync::mpsc;
    use std::sync::{Mutex, OnceLock};

    type Job = Box<dyn FnOnce() + Send>;

    pub(crate) fn symbolic<R: Send + 'static>(body: impl FnOnce() -> R + Send + 'static) -> R {
        if crate::symbolic_guard::is_licensed() {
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
}
