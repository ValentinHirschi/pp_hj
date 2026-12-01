//! Regression tests for the edge cases found by the third verification of the point bank:
//! an append to a dangling symbolic link retried 1000 times (rewriting its whole first
//! version each time) and failed, and an append to a symbolic link to an empty file
//! replaced the link and left the real file empty; `pp_hj_cache append` refused empty
//! input files when it had to infer the family, and a merge of only empty files failed;
//! stale temporary files were probed with an exclusive lock on a read-only descriptor,
//! which fails with `EBADF` where `flock` is emulated with `fcntl` locks (NFS), so they
//! were never removed there; `pp_hj_cache recover` did not warn about a read without a
//! lock. Also: bank paths that name no regular file (a directory, a FIFO) are refused at
//! once by writers and readers.
//!
//! Two tests simulate file systems with `LD_PRELOAD` libraries built with `cc` (skipped
//! with a message where no C compiler is available or the library is not loaded): one
//! makes `flock` behave as on an NFS client (an exclusive lock needs a descriptor open for
//! writing, a shared one a descriptor open for reading, otherwise `EBADF`), the other
//! makes `flock` fail with `ENOSYS`.

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{Duration, Instant};

use pp_hj::Error;
use pp_hj::cache::grid::{grid_b_w, grid_b_z, physical_root_sheets};
use pp_hj::cache::manifest::{self, DownloadManifest};
use pp_hj::cache::thin::CrossingGroup;
use pp_hj::cache::{PointBank, records_identical};
use pp_hj::ew::{BoundaryRecord, BoundarySource, Family};
use pp_hj::symbolica::domains::float::{Complex, Float};
use pp_hj::symbolica::domains::rational::Rational;

/// SplitMix64: a small deterministic generator, so that failures are reproducible.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A scratch directory that is removed when the value is dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "pp_hj-cache-edges-{name}-{}-{}",
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&path).unwrap();
        Scratch(path)
    }

    fn file(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        // Files made read-only by a test must not stop the removal.
        #[cfg(unix)]
        if let Ok(entries) = std::fs::read_dir(&self.0) {
            use std::os::unix::fs::PermissionsExt;
            for entry in entries.flatten() {
                let _ =
                    std::fs::set_permissions(entry.path(), std::fs::Permissions::from_mode(0o700));
            }
        }
        if let Err(error) = std::fs::remove_dir_all(&self.0) {
            eprintln!("could not remove {}: {error}", self.0.display());
        }
    }
}

fn program() -> &'static str {
    env!("CARGO_BIN_EXE_pp_hj_cache")
}

/// The program with `arguments`, without inheriting `PP_HJ_CACHE_DIR` or an installed grid.
fn command(arguments: &[&dyn AsRef<std::ffi::OsStr>]) -> Command {
    let mut command = Command::new(program());
    command
        .args(arguments.iter().map(|a| a.as_ref()))
        .env_remove(pp_hj::cache::BANK_DIR_VARIABLE)
        // no default data directory either: the lookup sees no installed grid
        .env("XDG_DATA_HOME", std::env::temp_dir().join("pp_hj-tests-no-grid"));
    command
}

fn run(arguments: &[&dyn AsRef<std::ffi::OsStr>]) -> Output {
    finish(command(arguments), "pp_hj_cache")
}

/// Run `command` to its end, but fail (instead of hanging) if it takes more than a
/// minute, as a reader blocked on a FIFO would.
fn finish(mut command: Command, what: &str) -> Output {
    let mut child = command
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("the program starts");
    let started = Instant::now();
    loop {
        if child.try_wait().unwrap().is_some() {
            return child.wait_with_output().unwrap();
        }
        if started.elapsed() > Duration::from_secs(60) {
            let _ = child.kill();
            let output = child.wait_with_output().unwrap();
            panic!(
                "{what} hung for a minute and was killed; stderr:\n{}",
                text(&output.stderr)
            );
        }
        std::thread::sleep(Duration::from_millis(20));
    }
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

fn assert_success(output: &Output, what: &str) {
    assert!(
        output.status.success(),
        "{what} failed with {:?}:\nstdout:\n{}\nstderr:\n{}",
        output.status,
        text(&output.stdout),
        text(&output.stderr)
    );
}

fn assert_failure(output: &Output, what: &str, message: &str) {
    let stderr = text(&output.stderr);
    assert_eq!(
        output.status.code(),
        Some(1),
        "{what} should fail cleanly; stderr:\n{stderr}"
    );
    assert!(
        stderr.contains(message),
        "{what}: stderr lacks '{message}':\n{stderr}"
    );
}

fn exact(value: f64) -> Rational {
    Rational::try_from(value).expect("finite double")
}

fn physical_point(rng: &mut Rng, b: &Rational) -> CrossingGroup {
    let excess = 10f64.powf(6.0 * rng.unit() - 3.0);
    let cosine = 2.0 * rng.unit() - 1.0;
    let t = exact(-0.5 * excess * (1.0 - cosine) - 1.0e-9);
    let u = exact(-0.5 * excess * (1.0 + cosine) - 1.0e-9);
    let s = &(b - &t) - &u;
    CrossingGroup {
        b: b.clone(),
        s,
        t,
        u,
    }
}

fn synthetic_record(
    family: Family,
    point: [Rational; 3],
    seed: u64,
    digits: u32,
) -> BoundaryRecord {
    let mut rng = Rng(seed);
    let error = 10f64.powi(-(digits as i32) - 1);
    let row = |rng: &mut Rng| -> Vec<Complex<Float>> {
        (0..family.dimension())
            .map(|_| {
                Complex::new(
                    Float::with_val(64, rng.unit() - 0.5),
                    Float::with_val(64, rng.unit() - 0.5),
                )
            })
            .collect()
    };
    BoundaryRecord {
        family,
        root_sheets: physical_root_sheets(family, &point),
        point,
        coefficients: (0..5).map(|_| row(&mut rng)).collect(),
        errors: vec![vec![Float::with_val(53, error); family.dimension()]; 5],
        verified_digits: digits,
        provenance: format!("edge-case test record, {digits} digits"),
    }
}

fn groups(seed: u64, count: usize) -> Vec<CrossingGroup> {
    let mut rng = Rng(seed);
    (0..count)
        .map(|index| {
            let b = if index % 2 == 0 {
                grid_b_w()
            } else {
                grid_b_z()
            };
            physical_point(&mut rng, &b)
        })
        .collect()
}

/// A bank with the four crossings of every group; equal arguments give equal records.
fn bank_of(groups: &[CrossingGroup], family: Family, seed: u64, digits: u32) -> PointBank {
    let bank = PointBank::new();
    for (index, group) in groups.iter().enumerate() {
        for (crossing, point) in group.crossings().into_iter().enumerate() {
            bank.insert_record(&synthetic_record(
                family,
                point.clone(),
                seed + (8 * index + crossing) as u64,
                digits,
            ))
            .unwrap();
        }
    }
    bank
}

/// The names in `directory` that contain `pattern`.
fn names_containing(directory: &Path, pattern: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name.contains(pattern))
        .collect();
    names.sort();
    names
}

/// The id of a process that has exited (a child that was waited for).
fn dead_pid() -> u32 {
    let mut child = Command::new("true").spawn().expect("true runs");
    let pid = child.id();
    child.wait().unwrap();
    assert!(
        !Path::new(&format!("/proc/{pid}")).exists(),
        "process {pid} still exists"
    );
    pid
}

fn is_symlink(path: &Path) -> bool {
    std::fs::symlink_metadata(path).is_ok_and(|metadata| metadata.file_type().is_symlink())
}

/// Whether every record of `expected` is in the bank file `path`, identical.
fn holds_all(path: &Path, expected: &PointBank, family: Family) -> bool {
    let loaded = PointBank::open(path).unwrap();
    expected.infos(family).iter().all(|info| {
        loaded.record(info).unwrap().is_some_and(|record| {
            records_identical(&record, &expected.record(info).unwrap().unwrap())
        })
    })
}

/// Build the `LD_PRELOAD` library `name` from the C `source` (which must write the file
/// named by `$SHIM_MARK` from a constructor) in `directory`; `None` (after saying why)
/// where it cannot be built or is not loaded into the program.
fn build_shim(directory: &Path, name: &str, source: &str) -> Option<PathBuf> {
    let source_file = directory.join(format!("{name}.c"));
    let library = directory.join(format!("{name}.so"));
    std::fs::write(&source_file, source).unwrap();
    let built = Command::new("cc")
        .args(["-shared", "-fPIC", "-O2", "-o"])
        .arg(&library)
        .arg(&source_file)
        .output();
    match built {
        Ok(output) if output.status.success() => {}
        Ok(output) => {
            eprintln!(
                "skipped: cc could not build the {name} shim: {}",
                text(&output.stderr)
            );
            return None;
        }
        Err(error) => {
            eprintln!("skipped: no C compiler (cc: {error})");
            return None;
        }
    }
    let mark = directory.join(format!("{name}.loaded"));
    let output = Command::new(program())
        .arg("--version")
        .env("LD_PRELOAD", &library)
        .env("SHIM_MARK", &mark)
        .output()
        .unwrap();
    if !output.status.success() || !mark.exists() {
        eprintln!("skipped: LD_PRELOAD does not load the {name} shim into the program");
        return None;
    }
    Some(library)
}

/// The constructor every shim has: it proves that the library was loaded.
const SHIM_MARK: &str = r#"
#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <unistd.h>
__attribute__((constructor)) static void shim_mark(void) {
    const char *path = getenv("SHIM_MARK");
    if (path != NULL) {
        int fd = open(path, O_WRONLY | O_CREAT, 0644);
        if (fd >= 0) close(fd);
    }
}
"#;

/// `flock` as an NFS client implements it: emulated with whole-file `fcntl` locks, so an
/// exclusive lock needs a descriptor open for writing and a shared lock one open for
/// reading; otherwise the call fails with `EBADF`. Valid calls reach the real `flock`.
const NFS_FLOCK: &str = r#"
#include <sys/file.h>
#include <sys/syscall.h>
int flock(int fd, int operation) {
    int mode = fcntl(fd, F_GETFL);
    if (mode < 0) return -1;
    mode &= O_ACCMODE;
    if ((operation & LOCK_EX) && mode == O_RDONLY) { errno = EBADF; return -1; }
    if ((operation & LOCK_SH) && mode == O_WRONLY) { errno = EBADF; return -1; }
    return (int)syscall(SYS_flock, fd, operation);
}
"#;

/// `flock` on a file system without locks.
const NO_FLOCK: &str = r#"
int flock(int fd, int operation) { (void)fd; (void)operation; errno = ENOSYS; return -1; }
"#;

/// Item 1: a symbolic link stands for the file it points to, for every writer. An append
/// to a dangling link creates the link's target (with one link of the first version, not
/// 1000 rewrites and a failure); an append to a link to an empty file replaces the real
/// file and keeps the link; appends, compactions, saves and unpacks through links extend
/// or replace the file the link points to; loops and links into missing directories fail
/// at once and create nothing.
#[cfg(unix)]
#[test]
fn symbolic_links_stand_for_the_files_they_point_to() {
    use std::os::unix::fs::{MetadataExt, symlink};
    let scratch = Scratch::new("links");
    let family = Family::Nonplanar;
    let links = scratch.file("cache");
    let real = scratch.file("real");
    std::fs::create_dir_all(&links).unwrap();
    std::fs::create_dir_all(&real).unwrap();
    let bank = bank_of(&groups(401, 60), family, 100, 15);
    let more = bank_of(&groups(402, 3), family, 200, 15);
    let source = scratch.file("source.pphj");
    bank.save(family, &source).unwrap();
    let reference = std::fs::read(&source).unwrap();

    // A dangling relative link: the library creates its target, complete.
    let link = links.join("grown.pphj");
    symlink("../real/grown.pphj", &link).unwrap();
    let started = Instant::now();
    let report = bank.append(family, &link).unwrap();
    let first = started.elapsed();
    assert_eq!(report.appended, bank.len(family));
    assert!(is_symlink(&link), "the link was replaced");
    assert_eq!(std::fs::read(real.join("grown.pphj")).unwrap(), reference);
    assert_eq!(names_containing(&links, ".tmp-"), Vec::<String>::new());
    assert_eq!(names_containing(&real, ".tmp-"), Vec::<String>::new());

    // The same through the program, with an absolute link and a chain of two links.
    let chained = links.join("chained.pphj");
    symlink(links.join("middle.pphj"), &chained).unwrap();
    symlink(real.join("chained.pphj"), links.join("middle.pphj")).unwrap();
    let started = Instant::now();
    let output = run(&[&"append", &"--to", &chained, &source]);
    let through_program = started.elapsed();
    assert_success(&output, "append to a dangling chain of links");
    assert!(is_symlink(&chained) && is_symlink(&links.join("middle.pphj")));
    assert_eq!(std::fs::read(real.join("chained.pphj")).unwrap(), reference);

    // A link to an empty file: the real file is replaced by a complete one, the link stays.
    let empty_target = real.join("empty.pphj");
    std::fs::write(&empty_target, b"").unwrap();
    let to_empty = links.join("empty.pphj");
    symlink(&empty_target, &to_empty).unwrap();
    let report = bank.append(family, &to_empty).unwrap();
    assert!(report.repaired.as_deref().unwrap().contains("empty file"));
    assert!(
        is_symlink(&to_empty),
        "the link to the empty file was replaced"
    );
    assert_eq!(std::fs::read(&empty_target).unwrap(), reference);
    std::fs::write(&empty_target, b"").unwrap();
    assert_success(
        &run(&[&"append", &"--to", &to_empty, &source]),
        "append to a link to an empty file",
    );
    assert!(is_symlink(&to_empty));
    assert_eq!(std::fs::read(&empty_target).unwrap(), reference);

    // Appends, compactions and saves through a link change the file it points to.
    more.append(family, &link).unwrap();
    let target = real.join("grown.pphj");
    let inode = std::fs::metadata(&target).unwrap().ino();
    let compacted = PointBank::compact_file(&link).unwrap();
    assert_eq!(compacted.records, bank.len(family) + more.len(family));
    assert!(is_symlink(&link), "compaction replaced the link");
    assert_ne!(std::fs::metadata(&target).unwrap().ino(), inode);
    assert!(holds_all(&target, &bank, family) && holds_all(&target, &more, family));
    more.save(family, &link).unwrap();
    assert!(is_symlink(&link), "save replaced the link");
    assert_eq!(
        PointBank::open(&target).unwrap().len(family),
        more.len(family)
    );
    assert_success(&run(&[&"compact", &link]), "compact through a link");
    assert_success(
        &run(&[&"merge", &source, &link, &"--output", &link]),
        "merge onto a link",
    );
    assert!(is_symlink(&link));
    assert!(holds_all(&target, &bank, family) && holds_all(&target, &more, family));
    PointBank::verify_file(&link, true).unwrap();
    assert_eq!(names_containing(&links, ".tmp-"), Vec::<String>::new());
    assert_eq!(names_containing(&real, ".tmp-"), Vec::<String>::new());

    // Stale temporary files sit next to the file a link points to; cleaning the link
    // finds them there.
    let stale = real.join(format!("grown.pphj.tmp-{}-0", dead_pid()));
    std::fs::write(&stale, vec![1u8; 100]).unwrap();
    let cleaned = PointBank::clean_temporaries(&link).unwrap();
    assert_eq!(cleaned.removed.len(), 1, "{cleaned:?}");
    assert!(!stale.exists());

    // An unpack onto a linked name writes the file the link points to.
    let small = scratch.file("small.pphj");
    more.save(family, &small).unwrap();
    let compressed = scratch.file("small.pphj.gz");
    manifest::gzip_file(&small, &compressed).unwrap();
    let download = DownloadManifest {
        schema: manifest::MANIFEST_SCHEMA.into(),
        format_version: pp_hj::cache::SCHEMA_VERSION,
        description: "test".into(),
        compression: manifest::COMPRESSION.into(),
        files: vec![manifest::describe(&small, &compressed, serde_json::Value::Null).unwrap()],
    };
    symlink(real.join("unpacked.pphj"), links.join("small.pphj")).unwrap();
    let unpacked = manifest::unpack(&download, &compressed, &links).unwrap();
    assert_eq!(unpacked, links.join("small.pphj"));
    assert!(is_symlink(&unpacked));
    assert_eq!(
        std::fs::read(real.join("unpacked.pphj")).unwrap(),
        std::fs::read(&small).unwrap()
    );

    // A loop of links and a link into a missing directory: errors at once, nothing made.
    let loop_a = links.join("loop_a.pphj");
    symlink("loop_b.pphj", &loop_a).unwrap();
    symlink("loop_a.pphj", links.join("loop_b.pphj")).unwrap();
    let started = Instant::now();
    match bank.append(family, &loop_a) {
        Err(Error::InvalidInput(message)) => assert!(message.contains("levels"), "{message}"),
        other => panic!("append to a loop of links: {other:?}"),
    }
    assert!(matches!(
        bank.save(family, &loop_a),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        PointBank::compact_file(&loop_a),
        Err(Error::InvalidInput(_))
    ));
    let nowhere = links.join("nowhere.pphj");
    symlink(scratch.file("missing/dir/x.pphj"), &nowhere).unwrap();
    match bank.append(family, &nowhere) {
        Err(Error::Io(error)) => {
            let message = error.to_string();
            assert!(
                message.contains("nowhere.pphj") && message.contains("missing/dir"),
                "{message}"
            );
        }
        other => panic!("append to a link into a missing directory: {other:?}"),
    }
    let output = run(&[&"append", &"--to", &nowhere, &source]);
    assert_failure(
        &output,
        "append to a link into a missing directory",
        "nowhere.pphj",
    );
    let refused = started.elapsed();
    assert!(!scratch.file("missing").exists());
    assert!(
        refused < Duration::from_secs(10),
        "refusing took {refused:?}"
    );
    eprintln!(
        "first append through a dangling link: {first:?} (library), {through_program:?} \
         (program, chain of two links); loops and missing directories refused in {refused:?}"
    );
}

/// Item 1: a bank path that names no regular file is refused at once by writers (before
/// anything is written; the entry is not replaced) and by readers (before it is opened, so
/// a FIFO cannot block them).
#[cfg(unix)]
#[test]
fn paths_that_name_no_regular_file_are_refused_at_once() {
    let scratch = Scratch::new("special");
    let family = Family::Planar;
    let bank = bank_of(&groups(403, 2), family, 300, 15);
    let source = scratch.file("source.pphj");
    bank.save(family, &source).unwrap();
    let directory = scratch.file("directory.pphj");
    std::fs::create_dir_all(&directory).unwrap();
    let mut special = vec![directory.clone()];
    let fifo = scratch.file("fifo.pphj");
    match Command::new("mkfifo").arg(&fifo).status() {
        Ok(status) if status.success() => special.push(fifo.clone()),
        _ => eprintln!("mkfifo is not available: only the directory is checked"),
    }
    let link = scratch.file("link.pphj");
    std::os::unix::fs::symlink(special.last().unwrap(), &link).unwrap();
    special.push(link);
    for path in &special {
        let refused = |result: pp_hj::Result<()>, what: &str| match result {
            Err(Error::InvalidInput(message)) => {
                assert!(message.contains("not a regular file"), "{what}: {message}")
            }
            other => panic!("{what} of {}: {other:?}", path.display()),
        };
        refused(bank.append(family, path).map(drop), "append");
        refused(bank.save(family, path).map(drop), "save");
        refused(PointBank::compact_file(path).map(drop), "compact_file");
        for arguments in [
            vec!["append", "--to"],
            vec!["compact"],
            vec!["info"],
            vec!["verify"],
        ] {
            let mut command = command(&[]);
            command.args(&arguments).arg(path);
            if arguments[0] == "append" {
                command.arg(&source);
            }
            let output = finish(command, &format!("{arguments:?} {}", path.display()));
            assert_failure(&output, &format!("{arguments:?}"), "not a regular file");
        }
        let output = run(&[&"merge", &source, &"--output", path]);
        assert_failure(&output, "merge onto it", "not a regular file");
        // A directory is a valid input of append (its *.pphj files); anything else that
        // is not a regular file is refused.
        if !path.is_dir() {
            let output = run(&[&"append", &"--to", &scratch.file("t.pphj"), path]);
            assert_failure(&output, "append from it", "not a regular file");
        }
        let output = run(&[&"recover", path, &"--output", &scratch.file("r.pphj")]);
        assert_failure(&output, "recover of it", "not a regular file");
    }
    assert!(directory.is_dir());
    if special.contains(&fifo) {
        use std::os::unix::fs::FileTypeExt;
        assert!(
            std::fs::symlink_metadata(&fifo)
                .unwrap()
                .file_type()
                .is_fifo()
        );
    }
    // No temporary file was written next to any of them.
    assert_eq!(names_containing(&scratch.0, ".tmp-"), Vec::<String>::new());
    PointBank::verify_file(&source, true).unwrap();
}

/// Item 2: `pp_hj_cache append` skips empty input files when it infers the family of a
/// new or empty target, like merge, info and load_dir; with only empty inputs it appends
/// nothing (a missing target is created only with --family). A merge of only empty files
/// writes nothing, and one of empty files and record-less files of one family writes an
/// empty bank of that family.
#[test]
fn empty_inputs_add_nothing_when_appending_or_merging() {
    let scratch = Scratch::new("empty-inputs");
    let family = Family::Nonplanar;
    let bank = bank_of(&groups(404, 3), family, 400, 15);
    let jobs = scratch.file("jobs");
    std::fs::create_dir_all(&jobs).unwrap();
    let empty = jobs.join("a_empty.pphj");
    std::fs::write(&empty, b"").unwrap();
    let job = jobs.join("b_job.pphj");
    bank.save(family, &job).unwrap();

    // The verifier's case: an empty file first, the family comes from the other input.
    let target = scratch.file("t.pphj");
    let output = run(&[&"append", &"--to", &target, &empty, &job]);
    assert_success(&output, "append with an empty input");
    assert!(text(&output.stderr).contains("empty file"));
    assert_eq!(
        std::fs::read(&target).unwrap(),
        std::fs::read(&job).unwrap()
    );
    // A job directory holding an empty file, onto an empty target.
    let empty_target = scratch.file("empty_target.pphj");
    std::fs::write(&empty_target, b"").unwrap();
    assert_success(
        &run(&[&"append", &"--to", &empty_target, &jobs]),
        "append of a directory with an empty file onto an empty file",
    );
    assert_eq!(
        std::fs::read(&empty_target).unwrap(),
        std::fs::read(&job).unwrap()
    );
    // An empty file of either family is no conflict with an existing target either.
    assert_success(
        &run(&[&"append", &"--to", &target, &empty]),
        "append of an empty file to an existing target",
    );

    // Only empty inputs: nothing to append, nothing created; with --family an empty bank.
    let only_empty = scratch.file("only_empty");
    std::fs::create_dir_all(&only_empty).unwrap();
    std::fs::write(only_empty.join("x.pphj"), b"").unwrap();
    std::fs::write(only_empty.join("y.pphj"), b"").unwrap();
    let fresh = scratch.file("fresh.pphj");
    let output = run(&[&"append", &"--to", &fresh, &only_empty]);
    assert_success(&output, "append of only empty files");
    assert!(text(&output.stdout).contains("nothing to append"));
    assert!(!fresh.exists());
    std::fs::write(&empty_target, b"").unwrap();
    assert_success(
        &run(&[&"append", &"--to", &empty_target, &only_empty]),
        "append of only empty files onto an empty file",
    );
    assert_eq!(std::fs::metadata(&empty_target).unwrap().len(), 0);
    assert_success(
        &run(&[
            &"append",
            &"--to",
            &fresh,
            &"--family",
            &"planar",
            &only_empty,
        ]),
        "append of only empty files with --family",
    );
    let verified = PointBank::verify_file(&fresh, true).unwrap();
    assert_eq!(
        (verified.family, verified.record_frames),
        (Family::Planar, 0)
    );

    // Merges.
    let merged = scratch.file("merged.pphj");
    let output = run(&[&"merge", &only_empty, &"--output", &merged]);
    assert_success(&output, "merge of only empty files");
    assert!(text(&output.stdout).contains("nothing to merge"));
    assert!(!merged.exists());
    assert_success(
        &run(&[&"merge", &only_empty, &fresh, &"--output", &merged]),
        "merge of empty files and an empty bank",
    );
    let verified = PointBank::verify_file(&merged, true).unwrap();
    assert_eq!(
        (verified.family, verified.record_frames),
        (Family::Planar, 0)
    );
    assert_success(
        &run(&[&"merge", &jobs, &"--output", &merged]),
        "merge of a directory with an empty file",
    );
    assert_eq!(
        std::fs::read(&merged).unwrap(),
        std::fs::read(&job).unwrap()
    );
}

/// Item 3: where `flock` is emulated with `fcntl` locks (NFS), an exclusive lock needs a
/// descriptor open for writing. Stale temporary files are probed with one, so `clean`,
/// and the cleaning in compactions and saves, remove them there; files of a locked writer
/// stay. A file this user may not write is probed read-only and kept with a reason where
/// that probe is refused. Every other command works with these locks as well.
#[cfg(unix)]
#[test]
fn stale_temporaries_are_removed_where_flock_is_emulated_with_fcntl() {
    use std::os::unix::fs::PermissionsExt;
    let scratch = Scratch::new("nfs");
    let Some(shim) = build_shim(&scratch.0, "nfsflock", &format!("{SHIM_MARK}{NFS_FLOCK}")) else {
        return;
    };
    let nfs = |arguments: &[&dyn AsRef<std::ffi::OsStr>]| {
        let mut command = command(arguments);
        command.env("LD_PRELOAD", &shim);
        finish(command, "pp_hj_cache with NFS locks")
    };
    let family = Family::Planar;
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    let path = directory.join("bank.pphj");
    let bank = bank_of(&groups(405, 3), family, 500, 15);
    bank.save(family, &path).unwrap();
    let job = scratch.file("job.pphj");
    let job_bank = bank_of(&groups(406, 2), family, 600, 15);
    job_bank.save(family, &job).unwrap();
    let dead = dead_pid();
    let create = |name: String| {
        let file = directory.join(name);
        std::fs::write(&file, vec![7u8; 1000]).unwrap();
        file
    };

    // The shim really refuses an exclusive lock on a read-only descriptor: a compaction
    // (which locks the bank read-write) works, and the probe of the stale file must too.
    let stale = create(format!("bank.pphj.tmp-{dead}-0"));
    let locked = create(format!("bank.pphj.tmp-{dead}-1"));
    let holder = std::fs::File::open(&locked).unwrap();
    holder.lock().unwrap();
    let output = nfs(&[&"clean", &directory]);
    assert_success(&output, "clean with NFS locks");
    let stdout = text(&output.stdout);
    assert!(!stale.exists(), "clean kept the stale file:\n{stdout}");
    assert!(locked.exists(), "clean removed a locked file:\n{stdout}");
    assert!(stdout.contains("locked"), "{stdout}");

    // The cleaning inside a compaction, and a save, under the same locks.
    let stale = create(format!("bank.pphj.tmp-{dead}-2"));
    assert_success(&nfs(&[&"compact", &path]), "compact with NFS locks");
    assert!(!stale.exists(), "the compaction kept the stale file");
    let stale = create(format!("merged.pphj.tmp-{dead}-0"));
    let merged = directory.join("merged.pphj");
    assert_success(
        &nfs(&[&"merge", &job, &"--output", &merged]),
        "merge with NFS locks",
    );
    assert!(!stale.exists(), "the save kept the stale file");
    drop(holder);

    // A file this user may not write: probed read-only, which the emulation refuses, so
    // it stays with the reason; with real flock the read-only probe works.
    let read_only = create(format!("bank.pphj.tmp-{dead}-3"));
    std::fs::set_permissions(&read_only, std::fs::Permissions::from_mode(0o444)).unwrap();
    if std::fs::OpenOptions::new()
        .write(true)
        .open(&read_only)
        .is_ok()
    {
        eprintln!("this user may write read-only files (root?): the read-only probe is skipped");
    } else {
        let output = nfs(&[&"clean", &path]);
        assert_success(&output, "clean of a read-only file with NFS locks");
        assert!(read_only.exists());
        assert!(
            text(&output.stdout).contains("without write access"),
            "{}",
            text(&output.stdout)
        );
        let output = run(&[&"clean", &path]);
        assert_success(&output, "clean of a read-only file with flock");
        assert!(!read_only.exists(), "{}", text(&output.stdout));
    }
    let _ = std::fs::remove_file(&locked);

    // Every other command works with NFS locks and reads with locks (no warning).
    let fresh = directory.join("fresh.pphj");
    for (what, output) in [
        ("info", nfs(&[&"info", &path])),
        ("verify", nfs(&[&"verify", &path])),
        ("append", nfs(&[&"append", &"--to", &path, &job])),
        ("first append", nfs(&[&"append", &"--to", &fresh, &job])),
        (
            "merge onto a file",
            nfs(&[&"merge", &path, &job, &"--output", &merged]),
        ),
        (
            "recover",
            nfs(&[&"recover", &path, &"--output", &scratch.file("r.pphj")]),
        ),
    ] {
        assert_success(&output, &format!("{what} with NFS locks"));
        assert!(
            !text(&output.stderr).contains("without a lock"),
            "{what}: {}",
            text(&output.stderr)
        );
    }
    let mut defaults = command(&[&"defaults"]);
    defaults
        .env("LD_PRELOAD", &shim)
        .env(pp_hj::cache::BANK_DIR_VARIABLE, &directory);
    assert_success(&finish(defaults, "defaults"), "defaults with NFS locks");
    PointBank::verify_file(&path, true).unwrap();
    assert!(holds_all(&path, &bank, family) && holds_all(&path, &job_bank, family));
    assert_eq!(names_containing(&directory, ".tmp-"), Vec::<String>::new());
}

/// Item 4: `pp_hj_cache recover` warns when it read the file without a lock, as info,
/// verify, defaults and merge do.
#[test]
fn recover_warns_about_reads_without_a_lock() {
    let scratch = Scratch::new("recover-unlocked");
    let Some(shim) = build_shim(&scratch.0, "noflock", &format!("{SHIM_MARK}{NO_FLOCK}")) else {
        return;
    };
    let family = Family::Planar;
    let path = scratch.file("bank.pphj");
    bank_of(&groups(407, 2), family, 700, 15)
        .save(family, &path)
        .unwrap();
    let recovered = scratch.file("recovered.pphj");
    let mut recover = command(&[&"recover", &path, &"--output", &recovered]);
    recover.env("LD_PRELOAD", &shim);
    let output = finish(recover, "recover without locks");
    assert_success(&output, "recover without locks");
    assert!(
        text(&output.stderr).contains("read without a lock"),
        "{}",
        text(&output.stderr)
    );
    assert_eq!(
        std::fs::read(&recovered).unwrap(),
        std::fs::read(&path).unwrap()
    );
    // With locks there is no warning.
    let output = run(&[&"recover", &path, &"--output", &recovered]);
    assert_success(&output, "recover with locks");
    assert!(!text(&output.stderr).contains("without a lock"));
}

/// Whether this host can run the planted-link scenario: `fs.protected_symlinks` is on and
/// `unshare --map-root-user --map-auto` gives a user namespace with a subordinate uid 1000.
fn protected_symlinks_available() -> bool {
    let enabled = std::fs::read_to_string("/proc/sys/fs/protected_symlinks")
        .map(|s| s.trim() == "1")
        .unwrap_or(false);
    enabled
        && Command::new("unshare")
            .args(["--map-root-user", "--map-auto", "sh", "-c"])
            .arg("touch \"$1\" && chown -h 1000:1000 \"$1\"")
            .arg("sh")
            .arg(std::env::temp_dir().join(format!("pp_hj-userns-probe-{}", std::process::id())))
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .map(|status| status.success())
            .unwrap_or(false)
}

/// Writers must not follow a symbolic link that the kernel refuses to follow: with
/// `fs.protected_symlinks`, a link owned by another user in a sticky, world-writable
/// directory (as an attacker could plant in /tmp) must not make `save` or `append`
/// overwrite the file it points to. Runs in a user namespace where root is the calling
/// user and uid 1000 a subordinate uid that owns the planted links; skipped with a message
/// where that is not available.
#[test]
fn writers_do_not_follow_links_the_kernel_refuses() {
    let scratch = Scratch::new("protected-symlinks");
    let _ = std::fs::remove_file(
        std::env::temp_dir().join(format!("pp_hj-userns-probe-{}", std::process::id())),
    );
    if !protected_symlinks_available() {
        eprintln!(
            "skipped: fs.protected_symlinks is off or `unshare --map-root-user --map-auto` \
             with a subordinate uid is unavailable"
        );
        return;
    }
    let family = Family::Planar;
    let source = scratch.file("source.pphj");
    bank_of(&groups(505, 2), family, 500, 15)
        .save(family, &source)
        .unwrap();
    let script = r#"
set -u
BIN=$1; SRC=$2; W=$3
mkdir -p "$W/sticky" "$W/victim"
chmod 1777 "$W/sticky"
printf 'precious victim data\n' > "$W/victim/notes.txt"
: > "$W/victim/empty.pphj"
ln -s ../victim/notes.txt "$W/sticky/m.pphj"
ln -s ../victim/empty.pphj "$W/sticky/a.pphj"
ln -s ../victim/missing.pphj "$W/sticky/d.pphj"
chown -h 1000:1000 "$W/sticky/m.pphj" "$W/sticky/a.pphj" "$W/sticky/d.pphj"
"$BIN" merge "$SRC" --output "$W/sticky/m.pphj" 2>"$W/merge.err"; echo "merge=$?"
"$BIN" append --to "$W/sticky/a.pphj" "$SRC" 2>"$W/append.err"; echo "append=$?"
"$BIN" append --to "$W/sticky/d.pphj" "$SRC" 2>"$W/dangling.err"; echo "dangling=$?"
cat "$W/merge.err" "$W/append.err" "$W/dangling.err"
chown -R 0:0 "$W"
"#;
    let output = Command::new("unshare")
        .args([
            "--map-root-user",
            "--map-auto",
            "bash",
            "-c",
            script,
            "bash",
        ])
        .arg(program())
        .arg(&source)
        .arg(&scratch.0)
        .env_remove(pp_hj::cache::BANK_DIR_VARIABLE)
        .output()
        .expect("unshare runs");
    let stdout = text(&output.stdout);
    for line in ["merge=1", "append=1", "dangling=1"] {
        assert!(
            stdout.contains(line),
            "expected {line}; stdout:\n{stdout}\nstderr:\n{}",
            text(&output.stderr)
        );
    }
    assert!(
        stdout
            .matches("refuses to follow this symbolic link")
            .count()
            >= 3,
        "each writer must say why it refused; stdout:\n{stdout}"
    );
    assert_eq!(
        std::fs::read(scratch.file("victim/notes.txt")).unwrap(),
        b"precious victim data\n",
        "the file behind the planted link must be untouched"
    );
    assert_eq!(
        std::fs::metadata(scratch.file("victim/empty.pphj"))
            .unwrap()
            .len(),
        0,
        "the empty file behind the planted link must stay empty"
    );
    assert!(
        !scratch.file("victim/missing.pphj").exists(),
        "a dangling planted link must not create its target"
    );
}
