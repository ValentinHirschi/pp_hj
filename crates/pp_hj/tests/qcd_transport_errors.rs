//! Honest errors of transported QCD master vectors: a source moved by its errors stays
//! within the errors that the transport returns (the source's errors carried along the
//! path, coefficient by coefficient, plus the transport's own), for the kernel (the default
//! transport) and for the general route, which takes the carried errors from the kernel's
//! propagators.
//!
//! Every transport that the engine asks for is checked by a wrapper transport: the source
//! gets errors of a relative `rho` of each master's scale (large enough that what they
//! become at the destination dominates the transports' own errors in most coefficients;
//! where they would grow beyond a tenth of the coefficients, which the kernel refuses to
//! serve, by up to 1e15 at the end of the grid, `rho` is lowered by 1e-4 until it is
//! served), the source is
//! transported with them, then every coefficient is moved by 0.999 of its error in a
//! random direction and transported again (for the general route, which is linear, the move
//! alone is transported: the same difference without the cancellation of two large
//! values). The change at the destination must lie within the returned errors plus the
//! second transport's own error, coefficient by coefficient.
//!
//! * fast: one- and two-loop, both masses, at points next to the shipped records
//!   (`data/cache/qcd`), with the kernel; one loop with the general route;
//! * ignored (the full grid in `$PP_HJ_CACHE_DIR/qcd`, `pp_hj_cache qcd fetch`): the
//!   campaign's targets C1-C8 next to the grid's records, one and two loops, both masses,
//!   with the kernel (about a minute), and with the general route (hours; its two-loop top
//!   transports at C4 and C8, next to the collinear edge, take an hour and more each and
//!   are left out):
//!
//! ```text
//! cargo test --release -p pp_hj --test qcd_transport_errors -- --ignored --nocapture
//! ```
//!
//! Without a Symbolica licence the bodies run on one shared thread.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc;
use std::sync::{Arc, Mutex, OnceLock};

use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;
use pp_hj::masters::engine::{
    EngineOptions, GeneralRouteTransport, MasterEngine, MasterTransport, RegionPolicy, TransportBudget, TransportJob,
    TransportOutcome, VectorOrigin, VectorRequest,
};
use pp_hj::masters::kernel::KernelTransport;
use pp_hj::symbolica::domains::float::{Complex, Float, RealLike};
use pp_hj::symbolica::domains::rational::Rational;

type Job = Box<dyn FnOnce() + Send>;

/// Run a test body directly with a licence, else on one long-lived thread that owns
/// Symbolica's restricted state for every test of this binary.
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

fn modulus(z: &Complex<Float>) -> f64 {
    z.re.to_f64().hypot(z.im.to_f64())
}

/// What one checked transport showed.
#[derive(Debug)]
struct Seen {
    what: String,
    /// The largest change / (returned error + the second transport's own error).
    ratio: f64,
    /// The largest change and the largest returned error relative to `rho` times the
    /// master's scale at the destination: how much the source's errors grew.
    growth: f64,
    bound: f64,
}

/// A transport that checks every transport of the engine (module documentation).
struct Checked {
    inner: Arc<dyn MasterTransport>,
    /// The errors given to every source, relative to each master's scale.
    rho: f64,
    /// Transport the move alone (a linear transport) instead of the moved source.
    linear: bool,
    count: AtomicU64,
    seen: Mutex<Vec<Seen>>,
}

impl Checked {
    fn new(inner: Arc<dyn MasterTransport>, rho: f64, linear: bool) -> Checked {
        Checked {
            inner,
            rho,
            linear,
            count: AtomicU64::new(0),
            seen: Mutex::new(Vec::new()),
        }
    }
}

impl MasterTransport for Checked {
    fn name(&self) -> &'static str {
        "checked"
    }

    fn uses_symbolic_kernel(&self) -> bool {
        true
    }

    fn transport(&self, job: &TransportJob<'_>) -> pp_hj::Result<TransportOutcome> {
        let masters = job.values[0].len();
        let scale: Vec<f64> = (0..masters)
            .map(|i| job.values.iter().map(|row| modulus(&row[i])).fold(0.0, f64::max))
            .collect();
        let mut rho = self.rho;
        let (errors, outcome) = loop {
            let errors: Vec<Vec<f64>> = job.values.iter().map(|row| (0..row.len()).map(|i| rho * scale[i]).collect()).collect();
            match self.inner.transport(&TransportJob { errors: &errors, ..*job }) {
                Ok(outcome) => break (errors, outcome),
                // the source's errors grew beyond a tenth of a coefficient
                Err(pp_hj::Error::RustFlow(pp_hj::rustflow::Error::Accuracy(_))) if rho > 1e-30 => rho *= 1e-4,
                Err(error) => return Err(error),
            }
        };
        let mut state = 0x9E37_79B9_7F4A_7C15_u64 ^ self.count.fetch_add(1, Ordering::Relaxed);
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let bits = 192;
        let moved: Vec<Vec<Complex<Float>>> = job
            .values
            .iter()
            .zip(&errors)
            .map(|(row, errors)| {
                row.iter()
                    .zip(errors)
                    .map(|(v, e)| {
                        let angle = random() * std::f64::consts::TAU;
                        let (dx, dy) = (0.999 * e * angle.cos(), 0.999 * e * angle.sin());
                        if self.linear {
                            Complex::new(Float::with_val(bits, dx), Float::with_val(bits, dy))
                        } else {
                            Complex::new(v.re.clone() + Float::with_val(bits, dx), v.im.clone() + Float::with_val(bits, dy))
                        }
                    })
                    .collect()
            })
            .collect();
        let other = self.inner.transport(&TransportJob {
            values: &moved,
            errors: &errors,
            ..*job
        })?;
        let (mut ratio, mut growth, mut bound) = (0.0f64, 0.0f64, 0.0f64);
        for i in 0..masters {
            let end = outcome.values.iter().map(|row| modulus(&row[i])).fold(0.0, f64::max);
            for k in 0..outcome.values.len() {
                let (a, b) = (&outcome.values[k][i], &other.values[k][i]);
                let change = if self.linear {
                    modulus(b)
                } else {
                    (a.re.clone() - &b.re).to_f64().hypot((a.im.clone() - &b.im).to_f64())
                };
                let limit = outcome.errors[k][i] + other.relative_error * modulus(a).max(1.0);
                assert!(
                    change <= limit,
                    "{} {:?}: order {k} master {i}: change {change:e} beyond the error {:e} (own {:e})",
                    job.system,
                    job.mass,
                    outcome.errors[k][i],
                    other.relative_error
                );
                if limit > 0.0 {
                    ratio = ratio.max(change / limit);
                }
                if end > 0.0 {
                    growth = growth.max(change / end / rho);
                    bound = bound.max(outcome.errors[k][i] / end / rho);
                }
            }
        }
        let seen = Seen {
            what: format!(
                "{} {:?} {} segment(s), rho {rho:.0e}, {} charts, {} bits, own error {:.1e}",
                job.system,
                job.mass,
                job.path.len(),
                outcome.charts.charts,
                outcome.bits,
                outcome.relative_error
            ),
            ratio,
            growth,
            bound,
        };
        println!(
            "{}: growth of the source's errors {:.1e}, bound {:.1e}, largest change/bound {:.3}",
            seen.what, seen.growth, seen.bound, seen.ratio
        );
        self.seen.lock().unwrap().push(seen);
        Ok(outcome)
    }
}

/// `(pp4, s, t)` in units of the loop mass squared of a physical point (GeV^2) at the mass
/// ratio `pp4 = mH^2/m^2`.
fn point(pp4: &Rational, s: &Rational, t: &Rational) -> [Rational; 3] {
    let m2 = &Rational::from(15625) / pp4;
    [pp4.clone(), s / &m2, t / &m2]
}

fn rational(text: &str) -> Rational {
    pp_hj::cache::parse_rational(text).unwrap()
}

/// `(sqrt(s)^2, -z (s - mH^2))` in GeV^2 of `sqrt(s)` = `root` GeV (a decimal) and `z`.
fn physical(root: &str, z: &str) -> (Rational, Rational) {
    let r = pp_hj::params::decimal(root).unwrap();
    let s = &r * &r;
    let z = pp_hj::params::decimal(z).unwrap();
    let t = -(&z * &(&s - &Rational::from(15625)));
    (s, t)
}

/// Check every transport to `targets` (GeV^2) of the given systems and masses with a
/// transport (wrapped in [`Checked`]) over `directories`; returns the checks seen.
#[allow(clippy::too_many_arguments)]
fn check(
    inner: Arc<dyn MasterTransport>,
    rho: f64,
    linear: bool,
    directories: Vec<PathBuf>,
    budget: TransportBudget,
    targets: &[(&str, Rational, Rational)],
    systems: &[System],
    masses: &[(Mass, Rational)],
) -> Vec<Seen> {
    let checked = Arc::new(Checked::new(inner, rho, linear));
    let options = EngineOptions {
        directories,
        region: RegionPolicy::Anywhere,
        budget,
        ..EngineOptions::default()
    };
    let engine = MasterEngine::new(options, checked.clone());
    let mut requests = Vec::new();
    for (_, s, t) in targets {
        for (mass, pp4) in masses {
            for &system in systems {
                requests.push(VectorRequest {
                    system,
                    mass: *mass,
                    point: point(pp4, s, t),
                });
            }
        }
    }
    let results = engine.vectors(&requests, None);
    for (request, result) in requests.iter().zip(results) {
        let vector = result.unwrap_or_else(|e| panic!("{request:?}: {e}"));
        assert!(
            matches!(vector.origin, VectorOrigin::Transported { .. }),
            "{request:?} is a node, not a transport"
        );
    }
    let seen = std::mem::take(&mut *checked.seen.lock().unwrap());
    assert_eq!(seen.len(), requests.len(), "every request is one checked transport");
    assert!(seen.iter().all(|s| s.ratio <= 1.0));
    seen
}

fn shipped() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd")
}

/// Points next to the shipped records, none of them a node: around the validation point,
/// the corner of the grid, a high-energy line, the end of the grid, next to the two-loop
/// loci and the threshold.
fn near_the_shipped_records() -> Vec<(&'static str, Rational, Rational)> {
    [
        ("validation", "1000.7", "0.2899"),
        ("corner", "130.6", "0.9703"),
        ("high", "3010.3", "0.4801"),
        ("end", "30080.5", "0.0091"),
        ("loci", "2002.6", "0.2201"),
        ("threshold", "346.9", "0.3300"),
    ]
    .into_iter()
    .map(|(name, root, z)| {
        let (s, t) = physical(root, z);
        (name, s, t)
    })
    .collect()
}

/// The provider campaign's targets C1-C8 (GeV^2), next to records of the full grid.
fn campaign() -> Vec<(&'static str, Rational, Rational)> {
    [
        ("C1", "2253001/100", "-185350197/62500"),
        ("C2", "9006001/100", "-12959135241/1750000"),
        ("C3", "12327121/100", "-17901564723/250000"),
        ("C4", "20259001/100", "-243054513/250000"),
        ("C5", "64176121/100", "-70511882049/125000"),
        ("C6", "144024001/100", "-102592632363/250000"),
        ("C7", "576048001/100", "-5739684640491/1750000"),
        ("C8", "8116388281/100", "-20181571717347/250000"),
    ]
    .into_iter()
    .map(|(name, s, t)| (name, rational(s), rational(t)))
    .collect()
}

/// The grid's masses.
fn grid_masses() -> Vec<(Mass, Rational)> {
    Mass::ALL.iter().map(|&m| (m, m.pp4())).collect()
}

/// The full grid in `$PP_HJ_CACHE_DIR/qcd`; the ignored tests need it.
fn full_grid() -> PathBuf {
    let dir = std::env::var_os(pp_hj::cache::BANK_DIR_VARIABLE)
        .map(|d| PathBuf::from(d).join(pp_hj::masters::banks::BANK_SUBDIRECTORY))
        .expect("the full QCD grid: set PP_HJ_CACHE_DIR (pp_hj_cache qcd fetch installs it into $PP_HJ_CACHE_DIR/qcd)");
    assert!(dir.join("qcd-2l-top.pphj").exists(), "{} holds no full QCD grid", dir.display());
    dir
}

fn summary(seen: &[Seen]) -> (f64, f64) {
    (
        seen.iter().map(|s| s.ratio).fold(0.0, f64::max),
        seen.iter().map(|s| s.growth).fold(0.0, f64::max),
    )
}

#[test]
fn kernel_carries_the_source_errors_next_to_the_shipped_records() {
    symbolic(|| {
        let mut masses = grid_masses();
        // the validation card's top mass, off the grid: a segment that changes the mass
        // ratio as well
        let mt = pp_hj::params::decimal("173.0547").unwrap();
        masses.push((Mass::Top, &Rational::from(15625) / &(&mt * &mt)));
        let seen = check(
            Arc::new(KernelTransport::default()),
            1e-16,
            false,
            vec![shipped()],
            TransportBudget::default(),
            &near_the_shipped_records(),
            &[System::OneLoop, System::TwoLoop],
            &masses,
        );
        let (ratio, growth) = summary(&seen);
        println!("{} kernel transports: largest change/bound {ratio:.3}, largest growth {growth:.1e}", seen.len());
        // the errors grow along the transports; the check is not empty
        assert!(growth > 1.0);
    });
}

#[test]
fn general_route_carries_the_source_errors_next_to_the_shipped_records_at_one_loop() {
    symbolic(|| {
        let seen = check(
            Arc::new(GeneralRouteTransport::new()),
            1e-12,
            true,
            vec![shipped()],
            TransportBudget::general_route(),
            &near_the_shipped_records(),
            &[System::OneLoop],
            &grid_masses(),
        );
        let (ratio, growth) = summary(&seen);
        println!("{} general-route transports: largest change/bound {ratio:.3}, largest growth {growth:.1e}", seen.len());
        assert!(growth > 0.0);
    });
}

#[test]
#[ignore = "needs the full QCD grid in $PP_HJ_CACHE_DIR/qcd; about a minute"]
fn kernel_carries_the_source_errors_at_the_campaign_points() {
    symbolic(|| {
        let seen = check(
            Arc::new(KernelTransport::default()),
            1e-16,
            false,
            vec![full_grid()],
            TransportBudget::default(),
            &campaign(),
            &[System::OneLoop, System::TwoLoop],
            &grid_masses(),
        );
        let (ratio, growth) = summary(&seen);
        println!("{} kernel transports: largest change/bound {ratio:.3}, largest growth {growth:.1e}", seen.len());
    });
}

#[test]
#[ignore = "needs the full QCD grid in $PP_HJ_CACHE_DIR/qcd; hours (two-loop general-route transports)"]
fn general_route_carries_the_source_errors_at_the_campaign_points() {
    symbolic(|| {
        let all = campaign();
        let mut seen = check(
            Arc::new(GeneralRouteTransport::new()),
            1e-12,
            true,
            vec![full_grid()],
            TransportBudget::unlimited(),
            &all,
            &[System::OneLoop],
            &grid_masses(),
        );
        // two loops: every point at the bottom mass; at the top mass all but C4 and C8,
        // next to the collinear edge (an hour and more per transport on the general route)
        seen.extend(check(
            Arc::new(GeneralRouteTransport::new()),
            1e-12,
            true,
            vec![full_grid()],
            TransportBudget::unlimited(),
            &all,
            &[System::TwoLoop],
            &[(Mass::Bottom, Mass::Bottom.pp4())],
        ));
        let bulk: Vec<_> = all.into_iter().filter(|(name, _, _)| *name != "C4" && *name != "C8").collect();
        seen.extend(check(
            Arc::new(GeneralRouteTransport::new()),
            1e-12,
            true,
            vec![full_grid()],
            TransportBudget::unlimited(),
            &bulk,
            &[System::TwoLoop],
            &[(Mass::Top, Mass::Top.pp4())],
        ));
        let (ratio, growth) = summary(&seen);
        println!("{} general-route transports: largest change/bound {ratio:.3}, largest growth {growth:.1e}", seen.len());
    });
}
