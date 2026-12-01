//! Regression tests for the defects found by the second verification of the point bank:
//! first appends to a new file that were killed or failed left an empty file that broke
//! every later load; reader locks were mandatory, so file systems without `flock` could
//! not even read banks; save and compaction reset file permissions; killed writers left
//! temporary files behind for good; manifest entry names could point outside the
//! output directory; huge query limits were preallocated; `Chamber::from_key` accepted
//! impossible sign patterns.
//!
//! Some tests run the `pp_hj_cache` program in child processes: the kill loop, and the
//! file system without locks, which is simulated with an `LD_PRELOAD` library that makes
//! `flock` fail with `ENOSYS` (built with `cc`; the test is skipped with a message where
//! no C compiler is available or the library is not loaded).

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use pp_hj::Error;
use pp_hj::cache::grid::{grid_b_w, grid_b_z, physical_root_sheets};
use pp_hj::cache::manifest::{self, DownloadManifest};
use pp_hj::cache::thin::CrossingGroup;
use pp_hj::cache::{Chamber, FAMILIES, PointBank, Query, SourceQuery, records_identical};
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
            "pp_hj-cache-recovery-{name}-{}-{}",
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
    command(arguments).output().expect("the program starts")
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
        provenance: format!("recovery test record, {digits} digits"),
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

/// Item 1: an empty file (0 bytes), as an interrupted first append of the previous
/// version left it, is a bank without records for every reader, and the next append
/// replaces it by a complete file. A file holding only a header loads by scanning.
#[test]
fn an_empty_file_is_a_bank_without_records() {
    let scratch = Scratch::new("empty");
    let family = Family::Planar;
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    let bank = bank_of(&groups(301, 3), family, 100, 15);
    let job = directory.join("job.pphj");
    bank.save(family, &job).unwrap();
    let empty = directory.join("empty.pphj");
    std::fs::write(&empty, b"").unwrap();

    let loaded = PointBank::new();
    let report = loaded.load(&empty).unwrap();
    assert!(report.empty);
    assert_eq!((report.records_in_file, report.file_bytes), (0, 0));
    assert!(report.damage.as_deref().unwrap().contains("empty file"));
    assert_eq!(report.family, Family::Planar);
    assert!(report.unlocked.is_none());
    assert_eq!(loaded.total_len(), 0);
    let report = loaded.load_family(&empty, Family::Nonplanar).unwrap();
    assert!(report.empty && report.family == Family::Nonplanar);
    assert!(loaded.load_eager(&empty).unwrap().empty);
    assert!(loaded.recover(&empty).unwrap().empty);
    assert!(loaded.load_bytes(&[], "empty buffer").unwrap().empty);
    assert!(
        loaded
            .load_shared(std::sync::Arc::<[u8]>::from(Vec::new()), "empty")
            .unwrap()
            .empty
    );
    assert!(loaded.load_static(&[], "empty").unwrap().empty);
    assert_eq!(loaded.total_len(), 0);

    // Directory loads and the default banks accept the directory with the empty file.
    let reports = PointBank::new().load_dir(&directory).unwrap();
    assert_eq!(reports.len(), 2);
    assert!(reports[0].empty && !reports[1].empty);
    let defaults = pp_hj::cache::default_banks(std::slice::from_ref(&directory)).unwrap();
    assert!(defaults.sources.iter().any(|source| source.empty));
    for info in bank.infos(family) {
        assert!(defaults.bank.record(&info).unwrap().is_some());
    }

    // Verification stays strict; compaction has nothing to compact.
    match PointBank::verify_file(&empty, false) {
        Err(Error::Cache(message)) => assert!(message.contains("empty"), "{message}"),
        other => panic!("an empty file verified: {other:?}"),
    }
    assert!(matches!(
        PointBank::compact_file(&empty),
        Err(Error::Cache(_))
    ));

    // The CLI reads it as well.
    let info = run(&[&"info", &"--json", &empty]);
    assert_success(&info, "info of an empty file");
    let document: serde_json::Value = serde_json::from_slice(&info.stdout).unwrap();
    assert_eq!(document[0]["empty"], true);
    assert!(text(&info.stderr).contains("empty file"));
    let merged = scratch.file("merged.pphj");
    assert_success(
        &run(&[&"merge", &directory, &"--output", &merged]),
        "merge of a directory with an empty file",
    );
    assert_success(
        &command(&[&"defaults", &"--json"])
            .env(pp_hj::cache::BANK_DIR_VARIABLE, &directory)
            .output()
            .unwrap(),
        "defaults with an empty file in the cache directory",
    );

    // The next append replaces the empty file by a complete one (under its lock).
    let appended = bank.append(family, &empty).unwrap();
    assert_eq!(appended.appended, bank.len(family));
    assert!(appended.repaired.as_deref().unwrap().contains("empty file"));
    let verified = PointBank::verify_file(&empty, true).unwrap();
    assert_eq!(verified.live_records, bank.len(family));
    assert_eq!(std::fs::read(&empty).unwrap(), std::fs::read(&job).unwrap());

    // A file with a header only loads by scanning, and an append repairs it.
    let header_only = directory.join("header_only.pphj");
    std::fs::write(&header_only, &std::fs::read(&job).unwrap()[..128]).unwrap();
    let report = PointBank::new().load(&header_only).unwrap();
    assert!(!report.empty && report.damage.is_some() && report.records_in_file == 0);
    let repaired = bank.append(family, &header_only).unwrap();
    assert!(repaired.repaired.is_some());
    PointBank::verify_file(&header_only, true).unwrap();
}

/// A copy of the bank file `source` with one byte of its first record payload flipped:
/// the index still loads (lazily), the record fails its checksum when it is read.
fn damaged_copy(source: &Path, target: &Path) {
    let mut bytes = std::fs::read(source).unwrap();
    // Header (128), then a provenance frame (1 + 4 + text + 16), then the first record
    // frame; its payload starts 5 bytes after the frame kind.
    let text_length = u32::from_le_bytes(bytes[129..133].try_into().unwrap()) as usize;
    let record = 128 + 21 + text_length;
    assert_eq!(bytes[record], 0x02, "a record frame follows the text");
    bytes[record + 5 + 40] ^= 0x10;
    std::fs::write(target, bytes).unwrap();
}

/// Item 1: a first append that fails because its source is damaged creates nothing:
/// no file, no temporary file, and later loads of the directory work.
#[test]
fn a_failed_first_append_creates_nothing() {
    let scratch = Scratch::new("failed");
    let family = Family::Nonplanar;
    let source = scratch.file("source.pphj");
    bank_of(&groups(302, 2), family, 200, 15)
        .save(family, &source)
        .unwrap();
    let damaged = scratch.file("damaged.pphj");
    damaged_copy(&source, &damaged);
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    let job = directory.join("job.pphj");
    bank_of(&groups(303, 2), family, 300, 15)
        .save(family, &job)
        .unwrap();

    // Library: the lazily loaded source fails its checksum during the pre-check.
    let lazy = PointBank::open(&damaged).unwrap();
    let target = directory.join("new.pphj");
    match lazy.append(family, &target) {
        Err(Error::Cache(message)) => assert!(message.contains("checksum"), "{message}"),
        other => panic!("append from a damaged source: {other:?}"),
    }
    assert!(!target.exists(), "the failed append created the file");
    assert_eq!(names_containing(&directory, ".tmp-"), Vec::<String>::new());
    assert_eq!(PointBank::new().load_dir(&directory).unwrap().len(), 1);
    pp_hj::cache::default_banks(std::slice::from_ref(&directory)).unwrap();

    // The same through the program.
    let output = run(&[&"append", &"--to", &target, &damaged]);
    assert_failure(&output, "append from a damaged source", "checksum");
    assert!(!target.exists());
    assert_eq!(names_containing(&directory, ".tmp-"), Vec::<String>::new());
    assert_success(
        &command(&[&"defaults"])
            .env(pp_hj::cache::BANK_DIR_VARIABLE, &directory)
            .output()
            .unwrap(),
        "defaults after the failed append",
    );
    assert_success(
        &run(&[
            &"merge",
            &directory,
            &"--output",
            &scratch.file("merged.pphj"),
        ]),
        "merge after the failed append",
    );
    assert_success(&run(&[&"info", &job]), "info after the failed append");
}

/// Item 1: first appends to a new file killed at random early moments (the verifier's
/// kill.sh, 60 times) never leave an empty or broken file: the file is either missing
/// or complete and sealed, and the directory always loads, merges and serves as
/// `PP_HJ_CACHE_DIR`. Temporary files of killed appends are removed by `clean`.
#[test]
fn first_appends_killed_early_leave_no_broken_file() {
    let scratch = Scratch::new("kill-first");
    let family = Family::Nonplanar;
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    bank_of(&groups(304, 2), family, 400, 15)
        .save(family, directory.join("job.pphj"))
        .unwrap();
    let big = bank_of(&groups(305, 400), family, 500, 15);
    let big_file = scratch.file("big.pphj");
    big.save(family, &big_file).unwrap();
    let target = directory.join("new.pphj");
    // The duration of a complete first append, to aim the kills at it.
    let started = std::time::Instant::now();
    assert_success(
        &run(&[&"append", &"--to", &target, &big_file]),
        "timed first append",
    );
    let full = started.elapsed();
    let reference = std::fs::read(&target).unwrap();
    std::fs::remove_file(&target).unwrap();

    let mut rng = Rng(306);
    let (mut missing, mut complete, mut leftovers) = (0, 0, 0);
    let iterations = 60;
    for iteration in 0..iterations {
        // Half of the kills within the first 5 ms (process start, loading, the pre-check),
        // the others between 0.3 and 1.8 times the duration of a complete append.
        let delay = if iteration % 2 == 0 {
            std::time::Duration::from_secs_f64(0.005 * rng.unit())
        } else {
            full.mul_f64(0.3 + 1.5 * rng.unit())
        };
        let mut child = command(&[&"append", &"--to", &target, &big_file])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        std::thread::sleep(delay);
        let _ = child.kill();
        child.wait().unwrap();
        if target.exists() {
            let bytes = std::fs::read(&target).unwrap();
            assert!(!bytes.is_empty(), "iteration {iteration}: empty file left");
            assert_eq!(
                bytes, reference,
                "iteration {iteration}: the file is not the complete first version"
            );
            let info = run(&[&"info", &"--json", &target]);
            assert_success(&info, "info after a killed first append");
            assert!(text(&info.stdout).contains("\"sealed\": true"));
            complete += 1;
        } else {
            missing += 1;
        }
        leftovers += names_containing(&directory, "new.pphj.tmp-").len();
        assert_success(
            &command(&[&"defaults", &"--json"])
                .env(pp_hj::cache::BANK_DIR_VARIABLE, &directory)
                .output()
                .unwrap(),
            "defaults after a killed first append",
        );
        PointBank::new().load_dir(&directory).unwrap();
        assert_success(
            &run(&[
                &"merge",
                &directory,
                &"--output",
                &scratch.file("merged.pphj"),
            ]),
            "merge after a killed first append",
        );
        let _ = std::fs::remove_file(&target);
    }
    let temporaries = names_containing(&directory, ".tmp-");
    let clean = run(&[&"clean", &directory]);
    assert_success(&clean, "clean");
    assert_eq!(
        names_containing(&directory, ".tmp-"),
        Vec::<String>::new(),
        "clean kept: {}",
        text(&clean.stdout)
    );
    eprintln!(
        "{iterations} killed first appends (a complete one took {full:?}): {missing} left no \
         file, {complete} a complete file, 0 an empty or partial one; {leftovers} temporary \
         files seen after kills, {} left at the end and removed by clean",
        temporaries.len()
    );
}

/// Item 3: save and compaction replace a file with one that has the same permission bits
/// and, where the writer may set it, the same group.
#[cfg(unix)]
#[test]
fn save_and_compaction_keep_permissions_and_group() {
    use std::os::unix::fs::{MetadataExt, PermissionsExt};
    let scratch = Scratch::new("permissions");
    let family = Family::Planar;
    let path = scratch.file("shared.pphj");
    let first = bank_of(&groups(307, 2), family, 600, 14);
    first.append(family, &path).unwrap();
    bank_of(&groups(307, 2), family, 700, 16)
        .append(family, &path)
        .unwrap();
    // A mode no umask produces from the default 0666.
    let mode = 0o604;
    std::fs::set_permissions(&path, std::fs::Permissions::from_mode(mode)).unwrap();
    let mode_of = |path: &Path| std::fs::metadata(path).unwrap().mode() & 0o7777;
    let inode = std::fs::metadata(&path).unwrap().ino();
    PointBank::compact_file(&path).unwrap();
    assert_ne!(std::fs::metadata(&path).unwrap().ino(), inode, "replaced");
    assert_eq!(mode_of(&path), mode, "compaction");
    first.save(family, &path).unwrap();
    assert_eq!(mode_of(&path), mode, "save");
    assert_success(
        &run(&[&"merge", &path, &"--output", &path]),
        "merge onto itself",
    );
    assert_eq!(mode_of(&path), mode, "merge --output onto the input");
    assert_success(&run(&[&"compact", &path]), "compact");
    assert_eq!(mode_of(&path), mode, "pp_hj_cache compact");

    // The group, if this user belongs to a group other than the file's.
    let own_group = std::fs::metadata(&path).unwrap().gid();
    let groups = Command::new("id").arg("-G").output();
    let other = groups.ok().and_then(|output| {
        text(&output.stdout)
            .split_whitespace()
            .filter_map(|group| group.parse::<u32>().ok())
            .find(|&group| group != own_group)
    });
    match other {
        Some(group) => {
            std::os::unix::fs::chown(&path, None, Some(group)).unwrap();
            PointBank::compact_file(&path).unwrap();
            assert_eq!(std::fs::metadata(&path).unwrap().gid(), group, "group");
            first.save(family, &path).unwrap();
            assert_eq!(std::fs::metadata(&path).unwrap().gid(), group, "group");
            assert_eq!(mode_of(&path), mode);
            eprintln!("group {group} kept through compaction and save");
        }
        None => eprintln!("this user has a single group: the group check is skipped"),
    }
}

/// Item 4: temporary files of dead writers are removed by the next save or compaction of
/// their bank and by `clean`; those of live writers (this process, or a process that
/// holds the file locked) and files that only look similar are kept.
#[test]
fn stale_temporaries_are_removed() {
    let scratch = Scratch::new("stale");
    let family = Family::Planar;
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    let path = directory.join("bank.pphj");
    let bank = bank_of(&groups(308, 2), family, 800, 15);
    bank.save(family, &path).unwrap();
    let dead = dead_pid();
    let own = std::process::id();
    let create = |name: String| {
        let file = directory.join(name);
        std::fs::write(&file, vec![7u8; 1000]).unwrap();
        file
    };
    let stale = create(format!("bank.pphj.tmp-{dead}-0"));
    let stale_unpack = create(format!("bank.pphj.unpack-{dead}"));
    let live = create(format!("bank.pphj.tmp-{own}-999999"));
    let locked = create(format!("bank.pphj.tmp-{dead}-1"));
    let other = create(format!("other.pphj.tmp-{dead}-0"));
    let unrelated = [
        create(format!("bank.pphj.tmp-x{dead}-0")),
        create(format!("notes.txt.tmp-{dead}-0")),
        create("bank.pphj.tmp-".into()),
    ];
    // A writer elsewhere holds this one locked.
    let holder = std::fs::File::open(&locked).unwrap();
    holder.lock().unwrap();

    bank.save(family, &path).unwrap();
    assert!(
        !stale.exists() && !stale_unpack.exists(),
        "save removed them"
    );
    assert!(live.exists() && locked.exists() && other.exists());
    let report = PointBank::clean_temporaries(&path).unwrap();
    assert!(report.removed.is_empty());
    let reasons: Vec<&str> = report.kept.iter().map(|(_, why)| why.as_str()).collect();
    assert_eq!(reasons.len(), 2, "{reasons:?}");
    assert!(reasons.iter().any(|why| why.contains("is running")));
    assert!(reasons.iter().any(|why| why.contains("locked")));

    // Once the lock is released the dead writer's file goes, at the next compaction. Other
    // test threads spawn processes: a child forked while `holder` was open keeps a copy of
    // its descriptor, and so the lock, until it execs, which can take a while on a loaded
    // host. Retry the compaction for a few seconds instead of failing on that window.
    drop(holder);
    for _ in 0..50 {
        PointBank::compact_file(&path).unwrap();
        if !locked.exists() {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert!(!locked.exists() && live.exists() && other.exists());

    // `clean` on the directory considers every bank name.
    let output = run(&[&"clean", &directory]);
    assert_success(&output, "clean");
    assert!(text(&output.stdout).contains("1 stale temporary files removed"));
    assert!(!other.exists());
    assert!(live.exists(), "this process is alive");
    for file in &unrelated {
        assert!(file.exists(), "{} is not a temporary file", file.display());
    }
    PointBank::verify_file(&path, true).unwrap();

    // A save killed while writing leaves its temporary file; the next save removes it.
    let big = bank_of(&groups(309, 300), family, 900, 15);
    let big_file = scratch.file("big.pphj");
    big.save(family, &big_file).unwrap();
    let target = directory.join("merged.pphj");
    let mut rng = Rng(310);
    let mut left = Vec::new();
    for _ in 0..30 {
        let mut child = command(&[&"merge", &big_file, &"--output", &target])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        std::thread::sleep(std::time::Duration::from_secs_f64(0.4 * rng.unit()));
        let _ = child.kill();
        child.wait().unwrap();
        left = names_containing(&directory, "merged.pphj.tmp-");
        if !left.is_empty() {
            break;
        }
    }
    if left.is_empty() {
        eprintln!("no kill landed while the save was writing: the killed-save check is skipped");
    } else {
        big.save(family, &target).unwrap();
        assert_eq!(
            names_containing(&directory, "merged.pphj.tmp-"),
            Vec::<String>::new(),
            "the next save removed {left:?}"
        );
        eprintln!("the next save removed the leftover of a killed save: {left:?}");
    }
}

/// Item 5: manifest entries must name plain files; `unpack` refuses anything that could
/// write outside its output directory.
#[test]
fn manifest_names_must_be_plain_file_names() {
    for name in ["planar-full.pphj", "a.pphj.gz", "x..y"] {
        manifest::check_entry_name(name).unwrap();
    }
    for name in [
        "",
        ".",
        "..",
        "../evil.pphj",
        "/tmp/evil.pphj",
        "sub/evil.pphj",
        "..\\evil.pphj",
        "evil\0.pphj",
    ] {
        assert!(
            matches!(manifest::check_entry_name(name), Err(Error::Cache(_))),
            "{name:?} accepted"
        );
    }

    let scratch = Scratch::new("manifest");
    let family = Family::Planar;
    let bank_file = scratch.file("small.pphj");
    bank_of(&groups(311, 1), family, 1000, 15)
        .save(family, &bank_file)
        .unwrap();
    let compressed = scratch.file("small.pphj.gz");
    manifest::gzip_file(&bank_file, &compressed).unwrap();
    let entry = manifest::describe(&bank_file, &compressed, serde_json::Value::Null).unwrap();
    let good = DownloadManifest {
        schema: manifest::MANIFEST_SCHEMA.into(),
        format_version: pp_hj::cache::SCHEMA_VERSION,
        description: "test".into(),
        compression: manifest::COMPRESSION.into(),
        files: vec![entry],
    };
    let output = scratch.file("out");
    for (bank_name, compressed_name) in [
        ("../evil.pphj", "small.pphj.gz"),
        ("small.pphj", "../small.pphj.gz"),
        (scratch.file("evil.pphj").to_str().unwrap(), "small.pphj.gz"),
    ] {
        let mut bad = good.clone();
        bad.files[0].name = bank_name.into();
        bad.files[0].compressed_name = compressed_name.into();
        let manifest_file = scratch.file("bad.json");
        manifest::write_manifest(&manifest_file, &bad).unwrap();
        match manifest::read_manifest(&manifest_file) {
            Err(Error::Cache(message)) => assert!(message.contains("plain file name")),
            other => panic!("manifest with {bank_name:?} accepted: {other:?}"),
        }
        let unpack = run(&[
            &"unpack",
            &"--manifest",
            &manifest_file,
            &compressed,
            &"--output-dir",
            &output,
        ]);
        assert_failure(&unpack, "unpack with a bad name", "plain file name");
        assert!(matches!(
            manifest::unpack(&bad, &compressed, &output),
            Err(Error::Cache(_))
        ));
        assert!(!scratch.file("evil.pphj").exists());
    }
    // The good manifest still unpacks.
    let unpacked = manifest::unpack(&good, &compressed, &output).unwrap();
    assert_eq!(
        std::fs::read(unpacked).unwrap(),
        std::fs::read(&bank_file).unwrap()
    );
}

/// Item 6: a query limit beyond the number of records returns all candidates instead of
/// preallocating the limit (which aborted the process).
#[test]
fn huge_query_limits_return_every_candidate() {
    let scratch = Scratch::new("limits");
    let family = Family::Planar;
    let bank = bank_of(&groups(312, 30), family, 1100, 15);
    let target = groups(313, 1)[0].crossings()[0].clone();
    let chamber = Chamber::of(family, &target);
    let in_chamber: Vec<_> = bank
        .infos(family)
        .into_iter()
        .filter(|info| info.chamber == chamber)
        .collect();
    assert!(in_chamber.len() > 4);
    for limit in [in_chamber.len(), 1 << 40, usize::MAX] {
        for query in [
            SourceQuery::mass_ratio_first(limit),
            SourceQuery::euclidean(limit),
        ] {
            let found = bank.nearest_ranked_info(family, &target, &query);
            assert_eq!(found.len(), in_chamber.len());
        }
        assert_eq!(
            bank.nearest_info(family, &target, &Query::nearest(limit))
                .len(),
            in_chamber.len()
        );
        assert_eq!(
            BoundarySource::nearest(&bank, family, &target, limit)
                .unwrap()
                .len(),
            in_chamber.len()
        );
    }
    let mut filtered = SourceQuery::euclidean(usize::MAX);
    filtered.min_verified_digits = 16;
    assert!(
        bank.nearest_ranked_info(family, &target, &filtered)
            .is_empty()
    );
    filtered.min_verified_digits = 15;
    filtered.max_delta_b = Some(Rational::zero());
    let same_b = in_chamber
        .iter()
        .filter(|info| info.point[2] == target[2])
        .count();
    assert_eq!(
        bank.nearest_ranked_info(family, &target, &filtered).len(),
        same_b
    );

    let file = scratch.file("bank.pphj");
    bank.save(family, &file).unwrap();
    let point = format!(
        "--point={},{},{}",
        pp_hj::cache::format_rational(&target[0]),
        pp_hj::cache::format_rational(&target[1]),
        pp_hj::cache::format_rational(&target[2])
    );
    let output = run(&[&"nearest", &file, &point, &"--limit", &"1000000000000"]);
    assert_success(&output, "nearest with a huge limit");
    assert_eq!(
        text(&output.stdout).matches("distance").count(),
        in_chamber.len()
    );
}

/// Item 8: `Chamber::from_key` accepts exactly the keys of chambers that contain a point.
/// The reference set comes from a dense enumeration independent of the implementation:
/// many values of `b`, and for each, values of `s` and `t` on a grid plus every break
/// point (`0`, `b - 4`, `b`, `b - s`) with offsets on both sides.
#[test]
fn chamber_keys_are_exactly_those_of_points() {
    let r = |numerator: i64, denominator: i64| Rational::from((numerator, denominator));
    let mut reference = BTreeSet::new();
    let bs = [
        r(-3, 1),
        r(-1, 1),
        r(-1, 2),
        r(0, 1),
        r(1, 2),
        r(1, 1),
        r(2, 1),
        r(7, 2),
        r(4, 1),
        r(9, 2),
        r(5, 1),
        r(9, 1),
    ];
    let grid: Vec<Rational> = (-10..=10).map(|k| r(k, 1)).collect();
    let around = |value: &Rational, delta: &Rational| {
        vec![
            value.clone(),
            value - delta,
            value + delta,
            value / &r(2, 1),
        ]
    };
    for b in &bs {
        let four = r(4, 1);
        let mut ss = grid.clone();
        ss.extend(around(&(b - &four), &r(1, 3)));
        ss.extend(around(b, &r(1, 3)));
        ss.extend([r(1, 7), r(-1, 7)]);
        for s in &ss {
            let mut ts = grid.clone();
            ts.extend(around(&(b - s), &r(1, 5)));
            ts.extend([r(1, 11), r(-1, 11)]);
            for t in &ts {
                let point = [s.clone(), t.clone(), b.clone()];
                for family in FAMILIES {
                    reference.insert(Chamber::key_of(family, &point));
                }
            }
        }
    }
    let accepted: BTreeSet<u16> = (0..=u16::MAX)
        .filter(|&key| Chamber::from_key(key).is_some())
        .collect();
    assert_eq!(accepted, reference);
    for &key in &reference {
        assert_eq!(Chamber::from_key(key).unwrap().key(), key);
    }
    // The patterns named by the verifier, written out sign by sign.
    let key = |signs: [i8; 6]| -> u16 {
        signs
            .iter()
            .enumerate()
            .map(|(position, &sign)| {
                let code = if sign == 2 { 3 } else { (sign + 1) as u16 };
                code << (2 * position)
            })
            .sum()
    };
    // (s, t, u, b, 4 - b, 4 - b + s); 2 marks the missing sixth sign of a planar key.
    for impossible in [
        [1, -1, -1, -1, -1, 2], // b < 0 and 4 - b < 0
        [1, -1, -1, 0, 0, 2],   // b = 0 and 4 - b = 0
        [1, 1, 1, -1, 1, 2],    // s, t, u > 0 but b < 0
        [-1, -1, -1, 1, 1, 2],  // s, t, u < 0 but b > 0
        [0, 0, 0, 1, 1, 2],     // s = t = u = 0 but b > 0
        [1, -1, -1, 1, 1, -1],  // 4 - b > 0 and s > 0 but 4 - b + s < 0
        [-1, 1, -1, 1, -1, 1],  // 4 - b < 0 and s < 0 but 4 - b + s > 0
    ] {
        assert_eq!(Chamber::from_key(key(impossible)), None, "{impossible:?}");
    }
    // Physical chambers are accepted.
    for possible in [
        [1, -1, -1, 1, 1, 2],
        [1, -1, -1, 1, 1, 1],
        [-1, 1, -1, 1, 1, 1],
    ] {
        assert!(Chamber::from_key(key(possible)).is_some(), "{possible:?}");
    }
    eprintln!("{} chamber keys are realizable", reference.len());
}

/// The source of a library that makes `flock` fail with `ENOSYS`, as on a file system
/// without locks (the verifier's shim/noflock.c), and leaves a mark file when loaded.
const NOFLOCK_SOURCE: &str = r#"
#include <errno.h>
#include <fcntl.h>
#include <stdlib.h>
#include <unistd.h>
__attribute__((constructor)) static void noflock_mark(void) {
    const char *path = getenv("NOFLOCK_MARK");
    if (path != NULL) {
        int fd = open(path, O_WRONLY | O_CREAT, 0644);
        if (fd >= 0) close(fd);
    }
}
int flock(int fd, int operation) { (void)fd; (void)operation; errno = ENOSYS; return -1; }
"#;

/// Build the `flock` shim in `directory`; `None` (after saying why) where it cannot be
/// built or is not loaded into the program.
fn noflock_shim(directory: &Path) -> Option<PathBuf> {
    let source = directory.join("noflock.c");
    let library = directory.join("noflock.so");
    std::fs::write(&source, NOFLOCK_SOURCE).unwrap();
    let built = Command::new("cc")
        .args(["-shared", "-fPIC", "-O2", "-o"])
        .arg(&library)
        .arg(&source)
        .output();
    match built {
        Ok(output) if output.status.success() => {}
        Ok(output) => {
            eprintln!(
                "skipped: cc could not build the flock shim: {}",
                text(&output.stderr)
            );
            return None;
        }
        Err(error) => {
            eprintln!("skipped: no C compiler (cc: {error})");
            return None;
        }
    }
    let mark = directory.join("loaded");
    let output = Command::new(program())
        .arg("--version")
        .env("LD_PRELOAD", &library)
        .env("NOFLOCK_MARK", &mark)
        .output()
        .unwrap();
    if !output.status.success() || !mark.exists() {
        eprintln!("skipped: LD_PRELOAD does not load the flock shim into the program");
        return None;
    }
    Some(library)
}

/// Item 2: on a file system where `flock` fails (simulated with `LD_PRELOAD`), reads work
/// without the lock and say so, saves skip the lock, and appends and compactions fail
/// with an error that names the limitation and change nothing. Readers without locks
/// also survive concurrent appends of processes that have locks.
#[test]
fn reads_work_where_the_file_system_has_no_locks() {
    let scratch = Scratch::new("noflock");
    let Some(shim) = noflock_shim(&scratch.0) else {
        return;
    };
    let unlocked = |arguments: &[&dyn AsRef<std::ffi::OsStr>]| {
        let mut command = command(arguments);
        command.env("LD_PRELOAD", &shim);
        command
    };
    let family = Family::Planar;
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    let bank = bank_of(&groups(314, 3), family, 1200, 15);
    let path = directory.join("bank.pphj");
    bank.save(family, &path).unwrap();
    let job = scratch.file("job.pphj");
    let job_bank = bank_of(&groups(315, 2), family, 1300, 15);
    job_bank.save(family, &job).unwrap();

    let info = unlocked(&[&"info", &"--json", &path]).output().unwrap();
    assert_success(&info, "info without locks");
    assert!(
        text(&info.stderr).contains("read without a lock"),
        "{}",
        text(&info.stderr)
    );
    let document: serde_json::Value = serde_json::from_slice(&info.stdout).unwrap();
    assert!(document[0]["unlocked"].is_string());
    assert_eq!(document[0]["sealed"], true);
    let verify = unlocked(&[&"verify", &path]).output().unwrap();
    assert_success(&verify, "verify without locks");
    assert!(text(&verify.stderr).contains("read without a lock"));
    let defaults = unlocked(&[&"defaults", &"--json"])
        .env(pp_hj::cache::BANK_DIR_VARIABLE, &directory)
        .output()
        .unwrap();
    assert_success(&defaults, "defaults without locks");
    let document: serde_json::Value = serde_json::from_slice(&defaults.stdout).unwrap();
    assert!(document["sources"][0]["unlocked"].is_string());
    let shipped = PointBank::new();
    pp_hj::cache::load_embedded(&shipped).unwrap();
    assert_eq!(
        document["families"][0]["records"],
        bank.len(family) + shipped.len(family)
    );
    // A save onto a new and onto an existing file.
    let merged = directory.join("merged.pphj");
    assert_success(
        &unlocked(&[&"merge", &job, &"--output", &merged])
            .output()
            .unwrap(),
        "merge to a new file without locks",
    );
    assert_success(
        &unlocked(&[&"merge", &path, &job, &"--output", &merged])
            .output()
            .unwrap(),
        "merge onto an existing file without locks",
    );
    assert_eq!(
        PointBank::open(&merged).unwrap().len(family),
        bank.len(family) + job_bank.len(family)
    );

    // Appends and compactions need locks: a clear error, nothing changed or created.
    let before = std::fs::read(&path).unwrap();
    let append = unlocked(&[&"append", &"--to", &path, &job])
        .output()
        .unwrap();
    assert_failure(
        &append,
        "append without locks",
        "does not support file locks",
    );
    assert!(text(&append.stderr).contains("one file per job"));
    let compact = unlocked(&[&"compact", &path]).output().unwrap();
    assert_failure(
        &compact,
        "compact without locks",
        "does not support file locks",
    );
    assert_eq!(std::fs::read(&path).unwrap(), before);
    let fresh = directory.join("fresh.pphj");
    let append = unlocked(&[&"append", &"--to", &fresh, &job])
        .output()
        .unwrap();
    assert_failure(
        &append,
        "first append without locks",
        "does not support file locks",
    );
    assert!(!fresh.exists());
    assert_eq!(names_containing(&directory, ".tmp-"), Vec::<String>::new());

    // A file left unsealed by a killed append does not change: an unlocked load reads its
    // complete frames, an unlocked verification refuses it, both without waiting long.
    let unsealed_file = scratch.file("unsealed.pphj");
    let bytes = std::fs::read(&path).unwrap();
    std::fs::write(&unsealed_file, &bytes[..bytes.len() - 10]).unwrap();
    let started = std::time::Instant::now();
    let info = unlocked(&[&"info", &"--json", &unsealed_file])
        .output()
        .unwrap();
    assert_success(&info, "unlocked info of an unsealed file");
    assert!(text(&info.stdout).contains("\"sealed\": false"));
    let verify = unlocked(&[&"verify", &unsealed_file]).output().unwrap();
    assert_failure(&verify, "unlocked verify of an unsealed file", "footer");
    let waited = started.elapsed();
    assert!(
        waited < std::time::Duration::from_secs(5),
        "unlocked reads of a file that does not change took {waited:?}"
    );

    // Readers without locks while processes with locks append: every read succeeds, also
    // the strict verifications, which wait while the file keeps changing.
    let shared = scratch.file("shared.pphj");
    assert_success(&run(&[&"append", &"--to", &shared, &job]), "first append");
    let sources: Vec<PathBuf> = (0..6u64)
        .map(|k| {
            let file = scratch.file(&format!("source_{k}.pphj"));
            bank_of(&groups(316 + k, 150), family, 2000 + 1000 * k, 15)
                .save(family, &file)
                .unwrap();
            file
        })
        .collect();
    let mut unsealed = 0;
    let mut reads = 0;
    std::thread::scope(|scope| {
        let appenders: Vec<_> = sources
            .iter()
            .map(|source| {
                let shared = &shared;
                scope.spawn(move || run(&[&"append", &"--to", shared, source]))
            })
            .collect();
        let readers: Vec<_> = (0..3)
            .map(|reader| {
                let (shared, unlocked) = (&shared, &unlocked);
                scope.spawn(move || {
                    (0..16)
                        .map(|round| {
                            if (round + reader) % 3 != 2 {
                                unlocked(&[&"verify", &"--shallow", shared])
                                    .output()
                                    .unwrap()
                            } else {
                                unlocked(&[&"info", &"--json", shared]).output().unwrap()
                            }
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        for appender in appenders {
            assert_success(&appender.join().unwrap(), "append with locks");
        }
        for reader in readers {
            for output in reader.join().unwrap() {
                reads += 1;
                assert_success(&output, "read without locks during appends");
                if text(&output.stdout).contains("\"sealed\": false") {
                    unsealed += 1;
                }
            }
        }
    });
    let final_bank = PointBank::open(&shared).unwrap();
    PointBank::verify_file(&shared, true).unwrap();
    assert_eq!(final_bank.len(family), job_bank.len(family) + 6 * 600);
    for info in job_bank.infos(family) {
        assert!(records_identical(
            &final_bank.record(&info).unwrap().unwrap(),
            &job_bank.record(&info).unwrap().unwrap()
        ));
    }
    eprintln!(
        "{reads} unlocked reads (two thirds strict verifications) during 6 appends all \
         succeeded ({unsealed} loads saw an append in progress and read its complete frames); \
         unlocked info and verify of an unsealed, unchanging file took {waited:?}"
    );
}
