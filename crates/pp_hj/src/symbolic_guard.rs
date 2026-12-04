//! The one-thread rule of an unlicensed Symbolica, enforced without aborting.
//!
//! Symbolica without a licence (no valid `SYMBOLICA_LICENSE`) lets one thread per user
//! use its symbolic kernel. The first restricted use on a thread takes the per-user lock
//! file `symbolica-restricted-thread-0.lock` (in `SYMBOLICA_LOCK_DIR`, by default
//! `$XDG_RUNTIME_DIR/symbolica/locks` or `~/.cache/symbolica/locks`) and holds it until
//! that thread exits; when another thread, of this process or of another process of the
//! same user, then uses the kernel, Symbolica prints a notice and **aborts the process**.
//!
//! `pp_hj` touches the symbolic kernel when it derives [`crate::params::Parameters`]
//! (and evaluates their higher-precision accessors) and when it builds or runs the
//! electroweak engine ([`crate::ew::engine::EwEngine`], hence
//! [`crate::ew::provider::EwProvider`] and the electroweak part of
//! [`crate::calculator::Calculator`]). Every such entry point calls [`enter`] first, on
//! the calling thread and before touching Symbolica:
//!
//! * with a licence it returns at once and nothing is restricted;
//! * without one, the first thread that enters becomes the **owner** and may use all of
//!   `pp_hj`'s symbolic work, in any calculator, provider or engine of the process;
//! * any other thread gets [`Error::Unsupported`] with a message naming
//!   `SYMBOLICA_LICENSE` and the one-thread rule ([`is_licence_error`] recognises it;
//!   the Python module raises `pp_hj.LicenceError`), instead of an abort;
//! * ownership ends when the owner thread exits (a thread-local guard clears the record,
//!   as Symbolica releases its own permit then): the next thread that enters becomes the
//!   owner, also of engines and calculators built by the previous one. A thread that
//!   enters while the owner is still recorded waits up to [`OWNER_EXIT_WAIT`] for that
//!   record to clear before it is refused, so that a handover right after the owner was
//!   joined succeeds even when the join returns before the exiting thread has run its
//!   thread-local destructors (CPython before 3.13 does this for `Thread.join()` and
//!   `ThreadPoolExecutor.shutdown()`);
//! * on Linux, before a thread becomes the owner, the lock file is probed without
//!   taking it (by reading `/proc/locks`, so the probe never disturbs another process):
//!   if another process of the same user holds it, [`enter`] returns the same error
//!   instead of letting Symbolica abort;
//! * before a thread becomes the owner, Symbolica's lock directory is checked as Symbolica
//!   will check it at its first use: `SYMBOLICA_LOCK_DIR` must be a directory that only
//!   its owner can access (mode `0700`, e.g. made by `mktemp -d`), and the lock file in it
//!   a regular file this user can open. Otherwise [`enter`] returns the same kind of
//!   error, naming the directory, instead of letting Symbolica abort.
//!
//! Symbolica used outside `pp_hj` is not tracked: `pp_hj` cannot tell which thread holds
//! a permit taken that way. Code that uses Symbolica directly (through
//! [`crate::symbolica`]) without a licence must do so on the thread that uses `pp_hj`'s
//! symbolic work, and should call [`claim`] on it first, which makes it the owner, so that
//! other threads get the error from `pp_hj` instead of an abort from Symbolica. A thread
//! that used Symbolica directly and then enters `pp_hj` becomes the owner as usual. A
//! second copy of Symbolica in the process (such as the Python package `symbolica`
//! next to the `pp_hj` module) shares the per-user allowance and aborts as Symbolica
//! does.
//!
//! The HEFT and top-loop evaluations use no symbolic kernel per point and run on any
//! thread and any number of threads; their coupling prefactors are computed when the
//! [`crate::params::Parameters`] are derived.
//!
//! The probe is best effort: a process that takes the lock between the probe and the
//! owner's first symbolic operation still makes Symbolica abort, and on other systems
//! than Linux another process of the same user is not detected. Without a licence, run
//! one process at a time per user (or set `SYMBOLICA_LICENSE`).

use std::cell::RefCell;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicU8, Ordering};
use std::thread::ThreadId;
use std::time::{Duration, Instant};

use symbolica::license::LicenseManager;

use crate::{Error, Result};

/// The text every refusal of this module starts with ([`is_licence_error`]).
pub const LICENCE_MARKER: &str = "Symbolica is not licensed (SYMBOLICA_LICENSE is not set)";

/// The name of Symbolica's per-user lock file of the restricted thread.
pub const LOCK_FILE_NAME: &str = "symbolica-restricted-thread-0.lock";

/// The website where Symbolica licences are requested.
const WEBSITE: &str = "https://symbolica.io";

/// How long a thread that wants to become the owner waits for this process's lock to be
/// released when no owner is recorded: an owner thread that used Symbolica before
/// entering `pp_hj` drops pp_hj's record before Symbolica's permit when it exits. After
/// the wait the thread proceeds (the permit may be its own, taken by direct use).
const RELEASE_WAIT: Duration = Duration::from_millis(50);

/// How long a thread that is refused because another thread of this process is the
/// recorded owner first waits for that record to clear (the owner may be exiting: some
/// runtimes, such as CPython before 3.13, return from joining a thread before its
/// thread-local destructors, which clear the record, have run). Only refusals pay it.
pub const OWNER_EXIT_WAIT: Duration = Duration::from_millis(50);

/// The licence state, decided at the first call of [`is_licensed`]: 0 not yet known,
/// 1 licensed, 2 not licensed.
static LICENCE_STATE: AtomicU8 = AtomicU8::new(0);

/// The owner of the restricted state, while its thread lives.
static OWNER: Mutex<Option<Owner>> = Mutex::new(None);

#[derive(Clone, Debug)]
struct Owner {
    thread: ThreadId,
    name: Option<String>,
    /// The process that recorded it (a forked child does not inherit the permit).
    pid: u32,
}

/// Held in a thread-local of the owner thread; dropping it (when the thread exits)
/// clears the record. It is registered before the owner's first symbolic operation, so
/// its destructor runs after the one of Symbolica's permit (thread-local destructors run
/// in reverse order of registration).
struct Token {
    thread: ThreadId,
    pid: u32,
}

impl Drop for Token {
    fn drop(&mut self) {
        let mut owner = OWNER.lock().unwrap_or_else(|e| e.into_inner());
        if owner
            .as_ref()
            .is_some_and(|o| o.thread == self.thread && o.pid == self.pid)
        {
            *owner = None;
        }
    }
}

thread_local! {
    static TOKEN: RefCell<Option<Token>> = const { RefCell::new(None) };
}

/// Whether Symbolica is licensed in this process (`SYMBOLICA_LICENSE`, or a key set with
/// `LicenseManager::set_license_key`, which Symbolica requires before any other call).
///
/// Decided once, at the first call: without a key every `LicenseManager::is_licensed`
/// call of Symbolica starts a thread that contacts the licence server, which the entry
/// points of `pp_hj` must not repeat.
pub fn is_licensed() -> bool {
    match LICENCE_STATE.load(Ordering::Relaxed) {
        1 => true,
        2 => false,
        _ => {
            let licensed = LicenseManager::is_licensed();
            LICENCE_STATE.store(if licensed { 1 } else { 2 }, Ordering::Relaxed);
            licensed
        }
    }
}

/// Whether the calling thread is the current owner (unlicensed). The first call on a
/// thread also registers the token's destructor, before any symbolic operation of a
/// `pp_hj` entry point on that thread.
fn holds_token() -> bool {
    let pid = std::process::id();
    TOKEN
        .try_with(|token| token.borrow().as_ref().is_some_and(|t| t.pid == pid))
        .unwrap_or(false)
}

/// Check that the calling thread may use Symbolica's symbolic kernel for `what` (a
/// phrase such as "deriving the Standard Model parameters"), making it the owner when
/// no live thread is. Every `pp_hj` entry point that touches restricted Symbolica state
/// calls this first (module documentation).
///
/// # Errors
/// [`Error::Unsupported`] (recognised by [`is_licence_error`]) without a licence when
/// another thread of this process is the owner (after waiting up to
/// [`OWNER_EXIT_WAIT`] for it to exit), when another process of the same user holds
/// Symbolica's lock (Linux), or when Symbolica could not take its lock file
/// (`SYMBOLICA_LOCK_DIR` accessible by others, not a directory, or not writable).
pub fn enter(what: &str) -> Result<()> {
    if is_licensed() || holds_token() {
        return Ok(());
    }
    acquire(what, false)
}

/// Declare the calling thread the one thread of this process that uses Symbolica
/// without a licence, for code that uses Symbolica directly as well as through
/// `pp_hj`: call it before the first direct use, so that other threads get `pp_hj`'s
/// error instead of an abort when they ask `pp_hj` for symbolic work. Unlike [`enter`] it
/// does not wait when this process already holds Symbolica's lock (on this thread, which
/// only the caller knows). Returns at once with a licence.
///
/// # Errors
/// As [`enter`] when another live thread of this process is the owner, another process
/// holds the lock, or the lock directory is unusable.
pub fn claim() -> Result<()> {
    if is_licensed() || holds_token() {
        return Ok(());
    }
    acquire("claiming Symbolica for this thread", true)
}

/// The owner thread without a licence (`None` with a licence, or while no live thread
/// owns the restricted state: the next thread that calls [`enter`] becomes the owner).
pub fn owner() -> Option<ThreadId> {
    if is_licensed() {
        return None;
    }
    let owner = OWNER.lock().unwrap_or_else(|e| e.into_inner());
    owner
        .as_ref()
        .filter(|o| o.pid == std::process::id())
        .map(|o| o.thread)
}

/// Whether [`enter`] would accept the calling thread now (it does not become the owner
/// by this call). Without a licence it checks the lock directory as [`enter`] does,
/// including that the directory can be created and the lock file opened for reading and
/// writing, but creates and opens nothing (the permission tests use `access(2)` on Unix).
pub fn usable_here() -> bool {
    if is_licensed() || holds_token() {
        return true;
    }
    let owner = OWNER.lock().unwrap_or_else(|e| e.into_inner());
    match owner.as_ref().filter(|o| o.pid == std::process::id()) {
        Some(_) => false,
        None => {
            !matches!(probe::holder(), probe::Holder::Other(..))
                && lock_directory_problem(false).is_none()
        }
    }
}

/// Whether `error` is a refusal of this module (the one-thread rule of an unlicensed
/// Symbolica), also after `pp_hj` prefixed it with a point or contribution.
pub fn is_licence_error(error: &Error) -> bool {
    matches!(error, Error::Unsupported(message) if message.contains(LICENCE_MARKER))
}

fn describe(thread: ThreadId, name: Option<&str>) -> String {
    match name {
        Some(name) => format!("thread '{name}' ({thread:?})"),
        None => format!("thread {thread:?}"),
    }
}

fn current() -> String {
    let thread = std::thread::current();
    describe(thread.id(), thread.name())
}

fn remedy() -> String {
    format!(
        "or set SYMBOLICA_LICENSE (a licence is free for one core; for multicore use request \
         a trial licence at {WEBSITE})"
    )
}

fn refusal_owner(owner: &Owner, what: &str) -> Error {
    Error::Unsupported(format!(
        "{LICENCE_MARKER}: without a licence Symbolica's symbolic kernel may be used by one \
         thread per user, and Symbolica aborts the process when another thread uses it. In \
         this process pp_hj's symbolic work (deriving Parameters, building and running the \
         electroweak engine) belongs to {} until that thread exits, so {what} on {} is \
         refused. Do it on that thread, {}",
        describe(owner.thread, owner.name.as_deref()),
        current(),
        remedy()
    ))
}

fn refusal_process(pid: u32, path: &std::path::Path, what: &str) -> Error {
    Error::Unsupported(format!(
        "{LICENCE_MARKER}: without a licence Symbolica's symbolic kernel may be used by one \
         thread per user, and another process of this user (pid {pid}) holds that allowance \
         (lock file {}); Symbolica would abort this process, so {what} is refused. Wait \
         until that process has finished, {}",
        path.display(),
        remedy()
    ))
}

fn refusal_lock_directory(problem: &str, what: &str) -> Error {
    Error::Unsupported(format!(
        "{LICENCE_MARKER}: without a licence Symbolica takes a per-user lock file at its first \
         use and aborts the process when it cannot: {problem}. So {what} is refused. Point \
         SYMBOLICA_LOCK_DIR at a directory only you can access (e.g. `mktemp -d`, or `chmod \
         700` it) or unset it, {}",
        remedy()
    ))
}

fn acquire(what: &str, explicit: bool) -> Result<()> {
    let pid = std::process::id();
    let thread = std::thread::current();
    let owner_deadline = Instant::now() + OWNER_EXIT_WAIT;
    let mut owner = loop {
        let mut owner = OWNER.lock().unwrap_or_else(|e| e.into_inner());
        match owner.as_ref() {
            Some(record) if record.pid == pid => {
                // A live owner (its token clears the record when the thread exits; the
                // calling thread is not it: holds_token was false). It may be exiting:
                // wait a little, without the lock that its token's destructor takes.
                if Instant::now() >= owner_deadline {
                    return Err(refusal_owner(record, what));
                }
                drop(owner);
                std::thread::sleep(Duration::from_millis(1));
            }
            Some(_) => {
                // Recorded by the parent of a forked child: stale here.
                *owner = None;
                break owner;
            }
            None => break owner,
        }
    };
    if let Some(problem) = lock_directory_problem(true) {
        return Err(refusal_lock_directory(&problem, what));
    }
    let deadline = Instant::now() + RELEASE_WAIT;
    loop {
        match probe::holder() {
            probe::Holder::Free | probe::Holder::Unknown => break,
            probe::Holder::Other(holder, path) => return Err(refusal_process(holder, &path, what)),
            probe::Holder::ThisProcess => {
                // An exiting owner's permit, or one taken by direct use of Symbolica,
                // possibly on this thread: pp_hj cannot tell which thread holds it.
                if explicit || Instant::now() >= deadline {
                    break;
                }
                std::thread::sleep(Duration::from_millis(2));
            }
        }
    }
    let token = Token {
        thread: thread.id(),
        pid,
    };
    // A token inherited through fork() (another pid) is replaced; it is dropped only
    // after the record's lock is released, since its destructor takes that lock.
    let Ok(previous) = TOKEN.try_with(|slot| slot.borrow_mut().replace(token)) else {
        return Err(Error::Unsupported(format!(
            "{LICENCE_MARKER}: {what} was requested while {} is exiting",
            current()
        )));
    };
    *owner = Some(Owner {
        thread: thread.id(),
        name: thread.name().map(str::to_owned),
        pid,
    });
    drop(owner);
    drop(previous);
    Ok(())
}

/// What Symbolica would refuse about its lock directory or lock file, checked as Symbolica
/// checks them at its first restricted use (after which it aborts the process): `None`
/// when they are usable or cannot be located (Symbolica then decides). An explicit
/// `SYMBOLICA_LOCK_DIR` must be a directory with no permissions for group and others
/// (Symbolica repairs the mode of its default directory itself); the lock file in it, if
/// it exists, a regular file. With `create`, a missing directory is created as Symbolica
/// creates it (recursively, mode `0700`) and the lock file is opened as Symbolica opens it
/// (read and write, created with mode `0600` if missing) without being locked, which
/// leaves every lock on it untouched. Without `create` nothing is created or opened:
/// `access(2)` tests that the nearest existing ancestor of a missing directory, or the
/// directory of a missing lock file, is writable, and that an existing lock file can be
/// read and written (Unix).
fn lock_directory_problem(create: bool) -> Option<String> {
    let explicit = std::env::var_os("SYMBOLICA_LOCK_DIR").map(PathBuf::from);
    let (directory, name) = match explicit {
        Some(directory) => (directory, "SYMBOLICA_LOCK_DIR"),
        None => (
            probe::default_lock_directory()?,
            "Symbolica's lock directory",
        ),
    };
    let explicit = name == "SYMBOLICA_LOCK_DIR";
    let shown = directory.display();
    if directory.as_os_str().is_empty() {
        // Symbolica would "create" it (recursively, which succeeds) and then fail to
        // inspect it.
        return Some(format!("{name} is set but empty"));
    }
    let mut metadata = std::fs::symlink_metadata(&directory);
    if let Err(error) = &metadata
        && error.kind() == std::io::ErrorKind::NotFound
    {
        if !create {
            // Symbolica creates the directory recursively: its nearest existing ancestor
            // must be a directory this user can write to.
            let ancestor = directory
                .ancestors()
                .skip(1)
                .map(|a| {
                    if a.as_os_str().is_empty() {
                        Path::new(".")
                    } else {
                        a
                    }
                })
                .find(|a| std::fs::metadata(a).is_ok());
            return match ancestor {
                Some(a) if std::fs::metadata(a).is_ok_and(|m| m.is_dir()) => {
                    access::writable_directory(a)
                        .map(|problem| format!("{name} '{shown}' cannot be created: {problem}"))
                }
                Some(a) => Some(format!(
                    "{name} '{shown}' cannot be created: '{}' is not a directory",
                    a.display()
                )),
                None => Some(format!("{name} '{shown}' cannot be created")),
            };
        }
        let mut builder = std::fs::DirBuilder::new();
        builder.recursive(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt;
            builder.mode(0o700);
        }
        if let Err(error) = builder.create(&directory) {
            return Some(format!("{name} '{shown}' cannot be created: {error}"));
        }
        metadata = std::fs::symlink_metadata(&directory);
    }
    let metadata = match metadata {
        Ok(metadata) => metadata,
        Err(error) => return Some(format!("{name} '{shown}' cannot be inspected: {error}")),
    };
    if !metadata.file_type().is_dir() {
        return Some(format!("{name} '{shown}' is not a directory"));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = metadata.permissions().mode() & 0o777;
        if explicit && mode & 0o077 != 0 {
            return Some(format!(
                "{name} '{shown}' has mode {mode:03o}, but Symbolica requires that only its \
                 owner can access it (mode 700)"
            ));
        }
    }
    #[cfg(not(unix))]
    let _ = explicit;
    let file = directory.join(LOCK_FILE_NAME);
    let exists = match std::fs::symlink_metadata(&file) {
        Ok(metadata) if !metadata.file_type().is_file() => {
            return Some(format!(
                "the lock path '{}' is not a regular file",
                file.display()
            ));
        }
        Ok(_) => true,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => false,
        Err(error) => {
            return Some(format!(
                "the lock file '{}' cannot be inspected: {error}",
                file.display()
            ));
        }
    };
    if !create {
        // Symbolica opens the lock file for reading and writing, creating it if missing.
        let problem = if exists {
            access::read_write_file(&file)
        } else {
            access::writable_directory(&directory)
        };
        return problem.map(|problem| {
            format!(
                "the lock file '{}' cannot be opened: {problem}",
                file.display()
            )
        });
    }
    let mut options = std::fs::OpenOptions::new();
    options.read(true).write(true).create(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    if let Err(error) = options.open(&file) {
        return Some(format!(
            "the lock file '{}' cannot be opened: {error}",
            file.display()
        ));
    }
    None
}

/// Permission tests of [`lock_directory_problem`] without `create`: `access(2)` with the
/// process's real user, which creates and opens nothing (`None`: allowed, or not
/// testable on this platform).
mod access {
    use std::path::Path;

    #[cfg(unix)]
    unsafe extern "C" {
        fn access(path: *const std::ffi::c_char, mode: std::ffi::c_int) -> std::ffi::c_int;
    }

    #[cfg(unix)]
    fn denied(path: &Path, mode: std::ffi::c_int) -> Option<String> {
        use std::os::unix::ffi::OsStrExt;
        let Ok(name) = std::ffi::CString::new(path.as_os_str().as_bytes()) else {
            return Some("the path contains a NUL byte".into());
        };
        // SAFETY: access only reads the NUL-terminated path, which outlives the call.
        if unsafe { access(name.as_ptr(), mode) } == 0 {
            None
        } else {
            Some(std::io::Error::last_os_error().to_string())
        }
    }

    /// Whether files can be created in `directory` (write and search permission).
    pub(super) fn writable_directory(directory: &Path) -> Option<String> {
        #[cfg(unix)]
        {
            const W_OK_X_OK: std::ffi::c_int = 2 | 1;
            denied(directory, W_OK_X_OK)
                .map(|error| format!("'{}' is not writable ({error})", directory.display()))
        }
        #[cfg(not(unix))]
        {
            let _ = directory;
            None
        }
    }

    /// Whether `file` can be opened for reading and writing.
    pub(super) fn read_write_file(file: &Path) -> Option<String> {
        #[cfg(unix)]
        {
            const R_OK_W_OK: std::ffi::c_int = 4 | 2;
            denied(file, R_OK_W_OK)
        }
        #[cfg(not(unix))]
        {
            let _ = file;
            None
        }
    }
}

/// Symbolica's lock file, as Symbolica locates it (`SYMBOLICA_LOCK_DIR`, else the
/// per-user runtime or cache directory of the `directories` crate's
/// `ProjectDirs::from("io", "symbolica", "symbolica")`).
pub fn lock_file() -> Option<PathBuf> {
    if let Some(directory) = std::env::var_os("SYMBOLICA_LOCK_DIR") {
        return Some(PathBuf::from(directory).join(LOCK_FILE_NAME));
    }
    probe::default_lock_directory().map(|directory| directory.join(LOCK_FILE_NAME))
}

mod probe {
    // what a platform without a known lock directory leaves unused
    #![cfg_attr(not(any(target_os = "linux", target_os = "macos")), allow(dead_code, unused_imports))]

    use std::path::{Path, PathBuf};

    /// Who holds Symbolica's restricted-thread lock.
    pub(super) enum Holder {
        /// Nobody (or the file does not exist).
        Free,
        /// This process, on some thread.
        ThisProcess,
        /// Another process.
        Other(u32, PathBuf),
        /// Cannot tell on this system.
        Unknown,
    }

    fn absolute(value: Option<std::ffi::OsString>) -> Option<PathBuf> {
        value.map(PathBuf::from).filter(|path| path.is_absolute())
    }

    #[cfg(target_os = "linux")]
    pub(super) fn default_lock_directory() -> Option<PathBuf> {
        let home = absolute(std::env::var_os("HOME"));
        let base = absolute(std::env::var_os("XDG_RUNTIME_DIR"))
            .or_else(|| {
                absolute(std::env::var_os("XDG_CACHE_HOME"))
                    .or_else(|| home.map(|home| home.join(".cache")))
            })?
            .join("symbolica");
        Some(base.join("locks"))
    }

    #[cfg(target_os = "macos")]
    pub(super) fn default_lock_directory() -> Option<PathBuf> {
        absolute(std::env::var_os("HOME"))
            .map(|home| home.join("Library/Caches/io.symbolica.symbolica/locks"))
    }

    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    pub(super) fn default_lock_directory() -> Option<PathBuf> {
        None
    }

    #[cfg(target_os = "linux")]
    pub(super) fn holder() -> Holder {
        use std::os::unix::fs::MetadataExt;
        let Some(path) = super::lock_file() else {
            return Holder::Unknown;
        };
        let metadata = match std::fs::metadata(&path) {
            Ok(metadata) => metadata,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Holder::Free,
            Err(_) => return Holder::Unknown,
        };
        let Ok(locks) = std::fs::read_to_string("/proc/locks") else {
            return Holder::Unknown;
        };
        let (major, minor) = device_numbers(metadata.dev());
        let canonical = std::fs::canonicalize(&path).unwrap_or_else(|_| path.clone());
        let own = std::process::id();
        let mut this_process = false;
        for line in locks.lines() {
            let Some((pid, lock_major, lock_minor, inode)) = parse_flock(line) else {
                continue;
            };
            if inode != metadata.ino() {
                continue;
            }
            let same_device = (lock_major, lock_minor) == (major, minor);
            if !same_device && !opened_by(pid, &canonical) {
                continue;
            }
            if pid == own {
                this_process = true;
            } else {
                return Holder::Other(pid, path);
            }
        }
        if this_process {
            Holder::ThisProcess
        } else {
            Holder::Free
        }
    }

    #[cfg(not(target_os = "linux"))]
    pub(super) fn holder() -> Holder {
        Holder::Unknown
    }

    /// Major and minor numbers of a `st_dev` (glibc's encoding).
    #[cfg(target_os = "linux")]
    fn device_numbers(dev: u64) -> (u64, u64) {
        let major = ((dev >> 8) & 0xfff) | ((dev >> 32) & !0xfff);
        let minor = (dev & 0xff) | ((dev >> 12) & !0xff);
        (major, minor)
    }

    /// `(pid, major, minor, inode)` of a granted `FLOCK` line of `/proc/locks`, e.g.
    /// `2: FLOCK  ADVISORY  WRITE 1234 00:2e:5678 0 EOF` (waiting requests, marked
    /// `->`, are skipped).
    #[cfg(target_os = "linux")]
    fn parse_flock(line: &str) -> Option<(u32, u64, u64, u64)> {
        let mut fields = line.split_whitespace();
        fields.next()?;
        if fields.next()? != "FLOCK" {
            return None;
        }
        fields.next()?;
        fields.next()?;
        let pid: u32 = fields.next()?.parse().ok()?;
        let mut device = fields.next()?.split(':');
        let major = u64::from_str_radix(device.next()?, 16).ok()?;
        let minor = u64::from_str_radix(device.next()?, 16).ok()?;
        let inode = device.next()?.parse().ok()?;
        Some((pid, major, minor, inode))
    }

    /// Whether process `pid` has `path` open (for file systems whose `st_dev` differs from
    /// the device `/proc/locks` reports).
    #[cfg(target_os = "linux")]
    fn opened_by(pid: u32, path: &Path) -> bool {
        let Ok(entries) = std::fs::read_dir(format!("/proc/{pid}/fd")) else {
            return false;
        };
        entries
            .flatten()
            .any(|entry| std::fs::read_link(entry.path()).is_ok_and(|target| target == path))
    }

    #[cfg(all(test, target_os = "linux"))]
    mod tests {
        #[test]
        fn proc_locks_lines_are_parsed() {
            assert_eq!(
                super::parse_flock("241: FLOCK  ADVISORY  WRITE 416428 00:20:871585 0 EOF"),
                Some((416428, 0, 32, 871585))
            );
            assert_eq!(
                super::parse_flock("2: FLOCK  ADVISORY  WRITE 12 fd:01:99 0 EOF"),
                Some((12, 0xfd, 1, 99))
            );
            assert_eq!(
                super::parse_flock("1: POSIX  ADVISORY  READ 2322582 00:46:6912 1 2"),
                None
            );
            assert_eq!(
                super::parse_flock("3: -> FLOCK  ADVISORY  WRITE 7 00:20:5 0 EOF"),
                None
            );
            assert_eq!(super::device_numbers(100), (0, 100));
            assert_eq!(super::device_numbers((253 << 8) | 1), (253, 1));
        }
    }
}
