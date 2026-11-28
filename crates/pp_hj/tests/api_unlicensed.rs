//! Without a Symbolica licence `pp_hj` never lets Symbolica abort the process: every
//! entry point that needs Symbolica's symbolic kernel either works or returns the
//! licence error of `pp_hj::symbolic_guard` (module documentation there).
//!
//! Each case runs in a child process of this test binary with `SYMBOLICA_LICENSE`
//! removed and a private `SYMBOLICA_LOCK_DIR` (so that the cases, and other unlicensed
//! processes of the same user, do not compete for the per-user allowance). The parent
//! tests pass with and without a licence.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;
use std::sync::mpsc;

use pp_hj::calculator::{Calculator, NamedTerm, licence_status};
use pp_hj::ew::engine::EngineOptions;
use pp_hj::ew::provider::EwProvider;
use pp_hj::matrix_element::{AlphaS, FormFactorProvider, HelicitySelection};
use pp_hj::params::Parameters;
use pp_hj::symbolic_guard;
use pp_hj::{Contribution, Error, Result};

const S: f64 = 1.0e6;
const T: f64 = -2.957_458_221_065_934_05e5;
/// The old code's check_sa numbers (legacy card).
const TOP2: f64 = 1.1756452683972119e-3;
const EW2: f64 = 5.8687340870758073e-8;
const HEFT2: f64 = 2.1754014903880943e-3;

/// The environment variable that selects the case in a child process.
const CASE: &str = "PPHJ_UNLICENSED_CASE";

fn relative(value: f64, reference: f64) -> f64 {
    (value / reference - 1.0).abs()
}

/// Nanoseconds per call of `symbolic_guard::enter` on the calling thread, which must be
/// allowed to use Symbolica.
fn guard_cost() -> f64 {
    let calls = 1_000_000u32;
    let start = std::time::Instant::now();
    for _ in 0..calls {
        symbolic_guard::enter(std::hint::black_box("a measurement")).unwrap();
    }
    start.elapsed().as_secs_f64() * 1e9 / f64::from(calls)
}

fn terms(names: &[&str]) -> Vec<NamedTerm> {
    names.iter().map(|n| NamedTerm::parse(n).unwrap()).collect()
}

/// `f` must fail with the licence error; returns its message.
fn refused<T: std::fmt::Debug>(what: &str, outcome: Result<T>) -> String {
    match outcome {
        Err(error) if symbolic_guard::is_licence_error(&error) => {
            let message = error.to_string();
            assert!(
                message.contains("SYMBOLICA_LICENSE") && message.contains("one thread"),
                "{what}: {message}"
            );
            message
        }
        other => panic!("{what}: expected the licence error, got {other:?}"),
    }
}

fn ew2(calculator: &Calculator) -> Result<f64> {
    let points = calculator.invariants(vec![S], vec![T])?;
    Ok(calculator.evaluate(
        &terms(&["ew2"]),
        &points,
        AlphaS::Reference,
        HelicitySelection::Summed,
    )?[0][0])
}

fn heft_and_top(calculator: &Calculator) -> Result<(f64, f64)> {
    let points = calculator.invariants(vec![S], vec![T])?;
    let values = calculator.evaluate(
        &terms(&["heft2", "top2"]),
        &points,
        AlphaS::Reference,
        HelicitySelection::Summed,
    )?;
    Ok((values[0][0], values[1][0]))
}

fn legacy_calculator() -> Result<Calculator> {
    Calculator::builder()
        .legacy_param_card()
        .precision_target(1e-9)
        .build()
}

/// A private lock directory (owner-only, as Symbolica requires).
fn lock_directory(case: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!("pp_hj_locks_{case}_{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&directory, std::fs::Permissions::from_mode(0o700)).unwrap();
    }
    directory
}

fn child_command(case: &str, locks: &Path) -> Command {
    let mut command = Command::new(std::env::current_exe().unwrap());
    command
        .args([
            "--exact",
            &format!("child_{case}"),
            "--ignored",
            "--nocapture",
            "--test-threads",
            "1",
        ])
        .env_remove("SYMBOLICA_LICENSE")
        .env(CASE, case)
        .env("SYMBOLICA_HIDE_BANNER", "1")
        .env("SYMBOLICA_LOCK_DIR", locks);
    command
}

/// Run one case in a child process and check that it completed (no abort).
fn run_case(case: &str) {
    let locks = lock_directory(case);
    let output = child_command(case, &locks).output().unwrap();
    let _ = std::fs::remove_dir_all(&locks);
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    println!("{stdout}");
    assert!(
        output.status.success() && stdout.contains(&format!("CASE OK {case}")),
        "case {case} failed ({:?}):\n{stdout}\n{stderr}",
        output.status
    );
}

fn is_child(case: &str) -> bool {
    if std::env::var(CASE).as_deref() != Ok(case) {
        return false;
    }
    assert!(
        !licence_status().licensed,
        "the child must run without a licence"
    );
    true
}

/// A thread that does `work`, sends its result, and exits only when told to.
fn spawn_holder<R: Send + 'static>(
    work: impl FnOnce() -> R + Send + 'static,
) -> (R, mpsc::Sender<()>, std::thread::JoinHandle<()>) {
    let (result_sender, result) = mpsc::channel();
    let (release, released) = mpsc::channel::<()>();
    let handle = std::thread::Builder::new()
        .name("holder".into())
        .spawn(move || {
            result_sender.send(work()).unwrap();
            let _ = released.recv();
        })
        .unwrap();
    (result.recv().unwrap(), release, handle)
}

/// A calculator built on thread A, used on thread B: HEFT and top work on B, the
/// electroweak part, deriving parameters and building an electroweak provider are
/// refused while A lives; once A has exited, B becomes the owner and A's calculator
/// evaluates the electroweak amplitude on B.
#[test]
fn calculator_used_on_another_thread() {
    run_case("calculator_used_on_another_thread");
}

#[test]
#[ignore = "child process of calculator_used_on_another_thread"]
fn child_calculator_used_on_another_thread() {
    let case = "calculator_used_on_another_thread";
    if !is_child(case) {
        return;
    }
    let ((calculator, holder), release, handle) = spawn_holder(|| {
        let calculator = Arc::new(legacy_calculator().expect("calculator on its own thread"));
        let value = ew2(&calculator).expect("EW on the thread that built the calculator");
        assert!(relative(value, EW2) < 1e-9, "{value}");
        (calculator, std::thread::current().id())
    });
    assert_eq!(symbolic_guard::owner(), Some(holder));
    assert!(!symbolic_guard::usable_here());
    let (heft, top) = heft_and_top(&calculator).expect("HEFT and top on another thread");
    assert!(relative(heft, HEFT2) < 1e-12 && relative(top, TOP2) < 1e-9);
    let mut messages = vec![
        refused("EW evaluation", ew2(&calculator)),
        refused(
            "EW form factors",
            calculator.form_factors(
                Contribution::EwW,
                &calculator.invariants(vec![S], vec![T]).unwrap(),
                None,
            ),
        ),
        refused("a second calculator", Calculator::new()),
        refused(
            "Parameters::new",
            Parameters::new(calculator.parameters().inputs().clone()),
        ),
        refused(
            "EwProvider::new",
            EwProvider::new(calculator.parameters(), EngineOptions::default()),
        ),
    ];
    // A calculator from derived parameters needs no Symbolica: built and used for HEFT
    // here, refused for the electroweak part.
    let derived = Calculator::builder()
        .parameters(calculator.parameters().clone())
        .threads(2)
        .build()
        .expect("a calculator from derived parameters");
    let (heft_again, _) = heft_and_top(&derived).unwrap();
    assert_eq!(heft_again, heft);
    messages.push(refused("EW of the derived calculator", ew2(&derived)));
    assert!(messages[0].contains("'holder'"), "{}", messages[0]);
    println!("refused on thread B while A lives: {}", messages.len());
    println!("first message: {}", messages[0]);

    // A exits: its ownership ends, and B takes over A's calculator.
    release.send(()).unwrap();
    handle.join().unwrap();
    assert_eq!(symbolic_guard::owner(), None);
    assert!(symbolic_guard::usable_here());
    let value = ew2(&calculator).expect("EW on B after A has exited");
    assert!(relative(value, EW2) < 1e-9, "{value}");
    assert_eq!(symbolic_guard::owner(), Some(std::thread::current().id()));
    // The derived calculator is not in legacy mode: it evaluates at the requested masses
    // (no snapping), about 1e-7 from the old number.
    let value = ew2(&derived).expect("EW of the derived calculator on the owner");
    assert!(relative(value, EW2) < 1e-6, "{value}");
    Calculator::new().expect("a new calculator on the owner");
    println!(
        "symbolic_guard::enter on the owner thread without a licence: {:.1} ns per call",
        guard_cost()
    );
    println!("CASE OK {case}");
}

/// Parameters derived on thread A, an electroweak provider built on thread B: refused
/// while A lives (this aborted the process before), built once A has exited.
#[test]
fn parameters_then_provider_on_another_thread() {
    run_case("parameters_then_provider_on_another_thread");
}

#[test]
#[ignore = "child process of parameters_then_provider_on_another_thread"]
fn child_parameters_then_provider_on_another_thread() {
    let case = "parameters_then_provider_on_another_thread";
    if !is_child(case) {
        return;
    }
    let (parameters, release, handle) = spawn_holder(Parameters::legacy_param_card);
    refused(
        "EwProvider::new",
        EwProvider::new(&parameters, EngineOptions::default()),
    );
    refused(
        "higher-precision prefactor",
        parameters.stripped_prefactor_at(Contribution::Heft, &1.0f64),
    );
    // Binary64 accessors of a clone need no Symbolica.
    assert!(parameters.prefactor(Contribution::TopLoop).im != 0.0);
    release.send(()).unwrap();
    handle.join().unwrap();
    let provider = EwProvider::new(&parameters, EngineOptions::default())
        .expect("the provider once the parameters' thread has exited");
    assert!(provider.claim_calling_thread().unwrap());
    let points =
        pp_hj::kinematics::KinematicsBatch::from_s_t(vec![S], vec![T], parameters.mh2()).unwrap();
    let estimates = provider
        .form_factors_estimated(Contribution::EwW, &points, &[1e-6])
        .expect("the provider evaluates on the owner");
    assert!(estimates[0].relative_error <= 1e-6);
    println!("CASE OK {case}");
}

/// Symbolica used directly (not through pp_hj) on the thread that then uses pp_hj: that
/// thread becomes the owner (pp_hj cannot know which thread holds a permit taken outside
/// it, and does not refuse); `claim` before direct use makes the thread the owner
/// explicitly, so that other threads get pp_hj's error; when the owner exits, another
/// thread takes over, also when Symbolica's permit is released after pp_hj's record.
#[test]
fn symbolica_used_outside_pp_hj() {
    run_case("symbolica_used_outside_pp_hj");
}

#[test]
#[ignore = "child process of symbolica_used_outside_pp_hj"]
fn child_symbolica_used_outside_pp_hj() {
    let case = "symbolica_used_outside_pp_hj";
    if !is_child(case) {
        return;
    }
    // Direct use first, then pp_hj on the same thread, which then exits (its permit was
    // registered before pp_hj's record, so it is released after it).
    std::thread::spawn(|| {
        let atom = pp_hj::symbolica::parse!("x + 1");
        assert!(!atom.to_string().is_empty());
        let calculator = legacy_calculator().expect("pp_hj after direct use on this thread");
        assert!(relative(ew2(&calculator).unwrap(), EW2) < 1e-9);
        assert_eq!(symbolic_guard::owner(), Some(std::thread::current().id()));
    })
    .join()
    .unwrap();
    // A thread that claims Symbolica, uses it directly and through pp_hj, and lives on.
    let ((), release, handle) = spawn_holder(|| {
        symbolic_guard::claim().expect("claim before direct use");
        let atom = pp_hj::symbolica::parse!("y + 2");
        assert!(!atom.to_string().is_empty());
        let calculator = legacy_calculator().expect("a calculator after claim");
        assert!(relative(ew2(&calculator).unwrap(), EW2) < 1e-9);
    });
    refused(
        "a calculator while the claiming thread lives",
        Calculator::new(),
    );
    refused(
        "claim while another thread owns Symbolica",
        symbolic_guard::claim(),
    );
    release.send(()).unwrap();
    handle.join().unwrap();
    // That thread has exited: this one takes over.
    let calculator = legacy_calculator().expect("a calculator after the owner exited");
    assert!(relative(ew2(&calculator).unwrap(), EW2) < 1e-9);
    println!("CASE OK {case}");
}

/// Another process of the same user holding Symbolica's lock (Linux): a second process
/// gets the licence error instead of aborting.
#[cfg(target_os = "linux")]
#[test]
fn another_process_holds_symbolica() {
    run_case("another_process_holds_symbolica");
}

#[cfg(target_os = "linux")]
#[test]
#[ignore = "child process of another_process_holds_symbolica"]
fn child_another_process_holds_symbolica() {
    let case = "another_process_holds_symbolica";
    if !is_child(case) {
        return;
    }
    // This process takes Symbolica's lock (deriving parameters), then starts a second
    // process with the same lock directory.
    let calculator = legacy_calculator().expect("the first process");
    let locks = std::env::var_os("SYMBOLICA_LOCK_DIR").expect("a private lock directory");
    let output = child_command("another_process_second", Path::new(&locks))
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    println!("{stdout}");
    assert!(
        output.status.success() && stdout.contains("CASE OK another_process_second"),
        "second process failed ({:?}):\n{stdout}\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    // The first process is not disturbed by the probe.
    assert!(relative(ew2(&calculator).unwrap(), EW2) < 1e-9);
    println!("CASE OK {case}");
}

#[cfg(target_os = "linux")]
#[test]
#[ignore = "second process of another_process_holds_symbolica"]
fn child_another_process_second() {
    let case = "another_process_second";
    if !is_child(case) {
        return;
    }
    let message = refused("a calculator in a second process", Calculator::new());
    assert!(message.contains("another process"), "{message}");
    assert!(!symbolic_guard::usable_here());
    println!("second process: {message}");
    println!("CASE OK {case}");
}

/// The guard's own bookkeeping with a licence: nothing is restricted.
#[test]
fn nothing_is_restricted_with_a_licence() {
    if !symbolic_guard::is_licensed() {
        return;
    }
    let parameters = std::thread::spawn(Parameters::default).join().unwrap();
    let elsewhere = std::thread::spawn(move || Parameters::new(parameters.inputs().clone()))
        .join()
        .unwrap();
    assert!(elsewhere.is_ok());
    assert_eq!(symbolic_guard::owner(), None);
    assert!(symbolic_guard::usable_here());
    symbolic_guard::enter("a test").unwrap();
    assert!(!symbolic_guard::is_licence_error(&Error::Unsupported(
        "other".into()
    )));
    println!(
        "symbolic_guard::enter with a licence: {:.1} ns per call",
        guard_cost()
    );
}
