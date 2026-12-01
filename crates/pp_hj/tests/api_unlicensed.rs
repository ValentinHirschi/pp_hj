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

use pp_hj::cache::PointBank;
use pp_hj::calculator::{Calculator, NamedTerm, licence_status};
use pp_hj::ew::Family;
use pp_hj::ew::cell::SingularSet;
use pp_hj::ew::engine::{EngineOptions, EwEngine};
use pp_hj::ew::germ::{physical_root_sheets, root_germ};
use pp_hj::ew::projection::Projection;
use pp_hj::ew::provider::EwProvider;
use pp_hj::ew::seeds::{MemoryBoundarySource, load_seeds};
use pp_hj::ew::transport::{
    EwEvaluator, EwOptions, EwPoint, boundary_record, cached_boundary, cached_boundary_unchecked,
    coordinates,
};
use pp_hj::matrix_element::{AlphaS, FormFactorProvider, HelicitySelection};
use pp_hj::params::Parameters;
use pp_hj::symbolic_guard;
use pp_hj::{Contribution, Error, Result};

mod old_code;

const S: f64 = 1.0e6;
const T: f64 = -2.957_458_221_065_934_05e5;
/// The old code's check_sa numbers (its parameter card).
const TOP2: f64 = 1.1756452683972119e-3;
const EW2: f64 = 5.8687340870758073e-8;
/// `|EW|^2` at the card's masses differs from the old code's value (computed at its
/// grid's mass ratio) by about `1.7e-7`.
const EW2_SHIFT: f64 = 1e-6;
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

/// A calculator with the old code's parameter card.
fn old_card_calculator() -> Result<Calculator> {
    Calculator::builder()
        .inputs(old_code::card())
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
        let calculator = Arc::new(old_card_calculator().expect("calculator on its own thread"));
        let value = ew2(&calculator).expect("EW on the thread that built the calculator");
        assert!(relative(value, EW2) < EW2_SHIFT, "{value}");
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
    assert!(relative(value, EW2) < EW2_SHIFT, "{value}");
    assert_eq!(symbolic_guard::owner(), Some(std::thread::current().id()));
    // The derived calculator has the same parameters and gives the same number.
    let derived_value = ew2(&derived).expect("EW of the derived calculator on the owner");
    assert!(relative(derived_value, value) < 1e-9, "{derived_value}");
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
    let (parameters, release, handle) = spawn_holder(old_code::parameters);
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
        let calculator = old_card_calculator().expect("pp_hj after direct use on this thread");
        assert!(relative(ew2(&calculator).unwrap(), EW2) < EW2_SHIFT);
        assert_eq!(symbolic_guard::owner(), Some(std::thread::current().id()));
    })
    .join()
    .unwrap();
    // A thread that claims Symbolica, uses it directly and through pp_hj, and lives on.
    let ((), release, handle) = spawn_holder(|| {
        symbolic_guard::claim().expect("claim before direct use");
        let atom = pp_hj::symbolica::parse!("y + 2");
        assert!(!atom.to_string().is_empty());
        let calculator = old_card_calculator().expect("a calculator after claim");
        assert!(relative(ew2(&calculator).unwrap(), EW2) < EW2_SHIFT);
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
    let calculator = old_card_calculator().expect("a calculator after the owner exited");
    assert!(relative(ew2(&calculator).unwrap(), EW2) < EW2_SHIFT);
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
    let calculator = old_card_calculator().expect("the first process");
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
    assert!(relative(ew2(&calculator).unwrap(), EW2) < EW2_SHIFT);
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

/// The lower-level public functions of the electroweak module that use Symbolica's
/// restricted state return the licence error on a thread that is not the owner (each of
/// them aborted the process before); the helpers that use none work there.
#[test]
fn low_level_functions_on_another_thread() {
    run_case("low_level_functions_on_another_thread");
}

#[test]
#[ignore = "child process of low_level_functions_on_another_thread"]
fn child_low_level_functions_on_another_thread() {
    let case = "low_level_functions_on_another_thread";
    if !is_child(case) {
        return;
    }
    let ((engine, evaluator), release, handle) = spawn_holder(|| {
        let bank = PointBank::new();
        bank.load_dir(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache")).expect("shipped bank");
        let engine = EwEngine::new(Arc::new(bank), EngineOptions::default()).expect("engine");
        let evaluator = EwEvaluator::with_seeds(EwOptions::default()).expect("evaluator");
        (Arc::new(engine), Arc::new(evaluator))
    });
    let (planar, nonplanar) = (
        engine.system(Family::Planar),
        engine.system(Family::Nonplanar),
    );
    let info = engine.bank().infos(Family::Planar)[0].clone();
    let record = engine
        .bank()
        .record(&info)
        .unwrap()
        .expect("a stored record");
    // MadGraph's check point at the stored W mass ratio, which the shipped seeds serve.
    let mh2 = 125.09f64.powi(2);
    let check = EwPoint::from_invariants(S, T, mh2 - S - T, mh2, 80.385f64.powi(2)).unwrap();
    let target = check.crossings()[1].clone();
    let messages = [
        refused("Projection::new", Projection::new(1).map(|_| ())),
        refused(
            "Projection::with_cache",
            Projection::with_cache(1, None).map(|_| ()),
        ),
        refused(
            "EwEvaluator::new",
            EwEvaluator::new(Arc::new(MemoryBoundarySource::new()), EwOptions::default())
                .map(|_| ()),
        ),
        refused(
            "EwEvaluator::with_seeds",
            EwEvaluator::with_seeds(EwOptions::default()).map(|_| ()),
        ),
        refused("cached_boundary", cached_boundary(planar, &record)),
        refused(
            "EwEvaluator::masters",
            evaluator.masters(Family::Planar, &target),
        ),
        refused("EwEvaluator::evaluate", evaluator.evaluate(&check)),
    ];
    println!(
        "refused low-level calls on another thread: {}",
        messages.len()
    );
    // The shared projection exists (the engine built it): fetching it needs nothing.
    Projection::shared().expect("the shared projection, built already");
    // No restricted Symbolica state: exact arithmetic, symbol copies, conversions, and
    // work on the atoms of the loaded systems.
    assert_eq!(SingularSet::of_system(planar).unwrap().len(), 17);
    assert_eq!(load_seeds(planar, nonplanar).unwrap().len(), 16);
    let sheets = physical_root_sheets(Family::Planar, &info.point).unwrap();
    root_germ(planar, &sheets).unwrap();
    assert_eq!(coordinates(planar, &info.point).len(), 3);
    let boundary = cached_boundary_unchecked(planar, &record).unwrap();
    assert_eq!(
        boundary_record(planar, &boundary).unwrap().point,
        record.point
    );
    engine.singular(Family::Planar).cell(&info.point).unwrap();
    release.send(()).unwrap();
    handle.join().unwrap();
    // The owner has exited: this thread takes over, also the evaluator built there.
    cached_boundary(planar, &record).expect("on the new owner");
    evaluator
        .masters(Family::Planar, &target)
        .expect("the evaluator on the new owner");
    println!("CASE OK {case}");
}

/// A thread that asks while the owner thread is exiting waits for it (up to
/// `symbolic_guard::OWNER_EXIT_WAIT`) and takes over, instead of being refused; a thread
/// that asks while the owner lives on is refused after that wait.
#[test]
fn owner_exiting_hands_over() {
    run_case("owner_exiting_hands_over");
}

#[test]
#[ignore = "child process of owner_exiting_hands_over"]
fn child_owner_exiting_hands_over() {
    let case = "owner_exiting_hands_over";
    if !is_child(case) {
        return;
    }
    for round in 0..20 {
        let (parameters, release, holder) = spawn_holder(old_code::parameters);
        // A second thread asks while the owner lives (refused after the wait), then
        // releases the owner and asks at once, without joining it: the owner's exit is
        // under way, and the second thread takes over. It exits in turn, so that the
        // next round's holder becomes the owner again.
        let taker = std::thread::spawn(move || {
            let started = std::time::Instant::now();
            refused(
                "Parameters::new while the owner lives",
                Parameters::new(parameters.inputs().clone()),
            );
            let waited = started.elapsed();
            release.send(()).unwrap();
            let taken = Parameters::new(parameters.inputs().clone()).map(|_| ());
            let owner = symbolic_guard::owner() == Some(std::thread::current().id());
            (waited, format!("{taken:?}"), taken.is_ok() && owner)
        });
        let (waited, taken, took_over) = taker.join().unwrap();
        holder.join().unwrap();
        assert!(waited >= symbolic_guard::OWNER_EXIT_WAIT, "{waited:?}");
        assert!(took_over, "round {round}: {taken}");
    }
    println!("CASE OK {case}");
}

/// A `SYMBOLICA_LOCK_DIR` that Symbolica refuses (accessible by group or others, not a
/// directory, holding a lock path that is not a regular file, empty, not writable, or
/// holding a read-only lock file) gives the licence error naming it, instead of
/// Symbolica's abort at the owner's first symbolic operation, and `usable_here` says no
/// beforehand.
#[test]
fn unusable_lock_directory() {
    let base = lock_directory("unusable_lock_directory");
    let open = base.join("open");
    std::fs::create_dir_all(&open).unwrap();
    let file = base.join("file");
    std::fs::write(&file, b"not a directory").unwrap();
    let odd_lock = base.join("odd_lock");
    std::fs::create_dir_all(odd_lock.join(symbolic_guard::LOCK_FILE_NAME)).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&open, std::fs::Permissions::from_mode(0o755)).unwrap();
        std::fs::set_permissions(&odd_lock, std::fs::Permissions::from_mode(0o700)).unwrap();
    }
    let mut cases = vec![
        (file, "is not a directory"),
        (odd_lock, "not a regular file"),
        // Empty: Symbolica cannot inspect the directory "".
        (PathBuf::new(), "is set but empty"),
    ];
    if cfg!(unix) {
        cases.push((open, "has mode 755"));
    }
    // Permissions that usable_here tests without creating or opening anything: a
    // directory without write permission (the lock file cannot be created in it, nor a
    // missing directory below it) and a read-only lock file.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let read_only = base.join("read_only");
        std::fs::create_dir_all(&read_only).unwrap();
        let locked_file = base.join("locked_file");
        std::fs::create_dir_all(&locked_file).unwrap();
        std::fs::set_permissions(&locked_file, std::fs::Permissions::from_mode(0o700)).unwrap();
        let lock = locked_file.join(symbolic_guard::LOCK_FILE_NAME);
        std::fs::write(&lock, b"").unwrap();
        std::fs::set_permissions(&lock, std::fs::Permissions::from_mode(0o400)).unwrap();
        std::fs::set_permissions(&read_only, std::fs::Permissions::from_mode(0o500)).unwrap();
        // Permission bits do not bind a privileged user.
        if std::fs::write(read_only.join("probe"), b"").is_err() {
            cases.push((read_only.clone(), "cannot be opened"));
            cases.push((read_only.join("missing"), "cannot be created"));
            cases.push((locked_file, "cannot be opened"));
        }
    }
    for (directory, expected) in cases {
        let output = child_command("unusable_lock_directory", &directory)
            .env("PPHJ_EXPECTED", expected)
            .output()
            .unwrap();
        let stdout = String::from_utf8_lossy(&output.stdout);
        println!("{stdout}");
        assert!(
            output.status.success() && stdout.contains("CASE OK unusable_lock_directory"),
            "{} ({:?}):\n{stdout}\n{}",
            directory.display(),
            output.status,
            String::from_utf8_lossy(&output.stderr)
        );
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let _ = std::fs::set_permissions(
            base.join("read_only"),
            std::fs::Permissions::from_mode(0o700),
        );
    }
    let _ = std::fs::remove_dir_all(&base);
}

#[test]
#[ignore = "child process of unusable_lock_directory"]
fn child_unusable_lock_directory() {
    let case = "unusable_lock_directory";
    if !is_child(case) {
        return;
    }
    let expected = std::env::var("PPHJ_EXPECTED").unwrap();
    assert!(!symbolic_guard::usable_here());
    let message = refused_by_lock_directory(Calculator::new());
    assert!(message.contains(&expected), "{message}");
    println!("refused: {message}");
    println!("CASE OK {case}");
}

/// A missing `SYMBOLICA_LOCK_DIR` below a writable directory is usable: `usable_here`
/// says so without creating it, and `enter` creates it with mode 0700, as Symbolica does.
#[test]
fn missing_lock_directory_is_usable() {
    let case = "missing_lock_directory";
    let base = lock_directory(case);
    let missing = base.join("nested").join("locks");
    let output = child_command(case, &missing).output().unwrap();
    let stdout = String::from_utf8_lossy(&output.stdout);
    let _ = std::fs::remove_dir_all(&base);
    assert!(
        output.status.success() && stdout.contains("CASE OK missing_lock_directory"),
        "{:?}:\n{stdout}\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
#[ignore = "child process of missing_lock_directory_is_usable"]
fn child_missing_lock_directory() {
    let case = "missing_lock_directory";
    if !is_child(case) {
        return;
    }
    let directory = PathBuf::from(std::env::var_os("SYMBOLICA_LOCK_DIR").unwrap());
    assert!(symbolic_guard::usable_here());
    assert!(
        !directory.exists(),
        "usable_here created {}",
        directory.display()
    );
    symbolic_guard::enter("a test").unwrap();
    assert!(directory.is_dir());
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = std::fs::metadata(&directory).unwrap().permissions().mode() & 0o777;
        assert_eq!(mode, 0o700, "{mode:o}");
    }
    println!("CASE OK {case}");
}

/// `outcome` must be the licence error about Symbolica's lock directory.
fn refused_by_lock_directory<T: std::fmt::Debug>(outcome: Result<T>) -> String {
    match outcome {
        Err(error) if symbolic_guard::is_licence_error(&error) => {
            let message = error.to_string();
            assert!(
                message.contains("SYMBOLICA_LICENSE") && message.contains("SYMBOLICA_LOCK_DIR"),
                "{message}"
            );
            message
        }
        other => panic!("expected the licence error, got {other:?}"),
    }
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
