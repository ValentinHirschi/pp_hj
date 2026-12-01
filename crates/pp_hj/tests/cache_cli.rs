//! Tests that run the `pp_hj_cache` program in separate processes: exit status on a closed
//! pipe, family checks of `append`, the size check of `thin` before writing, concurrent
//! appends from several processes with a final merge, appends killed in the middle, the
//! embedded shipped bank in a program without its source tree, the lookup order of the
//! default banks, and the hosting bundle of the full grid.
//!
//! Two tests need files that are not in the repository and are ignored by default:
//!
//! ```text
//! PPHJ_HOSTING_DIR=/directory/with/planar-full.pphj.gz/and/nonplanar-full.pphj.gz \
//! PPHJ_FULL_GRID=/directory/with/planar-full.pphj/and/nonplanar-full.pphj \
//!     cargo test --release -p pp_hj --test cache_cli -- --ignored
//! ```

use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use pp_hj::cache::grid::{grid_b_w, grid_b_z, physical_root_sheets};
use pp_hj::cache::manifest::{self, DownloadKind};
use pp_hj::cache::thin::CrossingGroup;
use pp_hj::cache::{FAMILIES, PointBank, family_name, records_identical};
use pp_hj::ew::{BoundaryRecord, BoundarySource, Family};
use pp_hj::symbolica::domains::float::{Complex, Float};
use pp_hj::symbolica::domains::rational::Rational;
use sha2::Digest;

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
            "pp_hj-cache-cli-{name}-{}-{}",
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

/// Run the program with `arguments`, without inheriting `PP_HJ_CACHE_DIR` or an installed
/// grid.
fn run(arguments: &[&dyn AsRef<std::ffi::OsStr>]) -> Output {
    Command::new(program())
        .args(arguments.iter().map(|a| a.as_ref()))
        .env_remove(pp_hj::cache::BANK_DIR_VARIABLE)
        // no default data directory either: the lookup sees no installed grid
        .env("XDG_DATA_HOME", std::env::temp_dir().join("pp_hj-tests-no-grid"))
        .output()
        .expect("the program starts")
}

fn assert_success(output: &Output, what: &str) {
    assert!(
        output.status.success(),
        "{what} failed with {:?}:\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn assert_failure(output: &Output, what: &str, message: &str) {
    let stderr = String::from_utf8_lossy(&output.stderr);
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
        provenance: format!("cli test record, {digits} digits"),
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

/// A bank with the four crossings of every group; record seeds depend only on `seed` and
/// the position, so equal arguments give equal records.
fn bank_of(groups: &[CrossingGroup], families: &[Family], seed: u64, digits: u32) -> PointBank {
    let bank = PointBank::new();
    for (index, group) in groups.iter().enumerate() {
        for (crossing, point) in group.crossings().into_iter().enumerate() {
            for &family in families {
                bank.insert_record(&synthetic_record(
                    family,
                    point.clone(),
                    seed + (8 * index + crossing) as u64,
                    digits,
                ))
                .unwrap();
            }
        }
    }
    bank
}

fn repository(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(relative)
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// BLAKE3 over the record digests in canonical order, as `pp_hj_cache defaults` prints it.
fn content_digest(bank: &PointBank, family: Family) -> String {
    let mut hasher = blake3::Hasher::new();
    for info in bank.infos(family) {
        hasher.update(&info.digest);
    }
    hasher.finalize().to_hex().to_string()
}

/// The program used to panic (exit status 101) when its standard output was closed
/// early, as by `head`. Now a closed pipe ends it successfully.
#[test]
fn a_closed_pipe_is_a_clean_exit() {
    for arguments in [
        vec![
            "info".to_owned(),
            repository("data/cache/planar.pphj").display().to_string(),
        ],
        vec![
            "info".to_owned(),
            "--json".to_owned(),
            repository("data/cache/nonplanar.pphj")
                .display()
                .to_string(),
        ],
    ] {
        let mut child = Command::new(program())
            .args(&arguments)
            .env_remove(pp_hj::cache::BANK_DIR_VARIABLE)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        // Close the read end before the program writes anything.
        drop(child.stdout.take());
        let output = child.wait_with_output().unwrap();
        assert_eq!(
            output.status.code(),
            Some(0),
            "{arguments:?}: stderr {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            output.stderr.is_empty(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

/// `append` used to accept inputs of the other family and report zero appended records.
#[test]
fn append_refuses_inputs_of_the_other_family() {
    let scratch = Scratch::new("append-family");
    let both = bank_of(&groups(81, 2), &FAMILIES, 100, 15);
    let planar = scratch.file("planar.pphj");
    let nonplanar = scratch.file("nonplanar.pphj");
    both.save(Family::Planar, &planar).unwrap();
    both.save(Family::Nonplanar, &nonplanar).unwrap();
    let target = scratch.file("target.pphj");
    assert_success(
        &run(&[&"append", &"--to", &target, &planar]),
        "first append",
    );
    let before = std::fs::read(&target).unwrap();
    let output = run(&[&"append", &"--to", &target, &nonplanar]);
    assert_failure(
        &output,
        "append of the other family",
        "expected a planar bank",
    );
    assert_eq!(std::fs::read(&target).unwrap(), before);
    // Mixed inputs without a target family are ambiguous.
    let fresh = scratch.file("fresh.pphj");
    assert_failure(
        &run(&[&"append", &"--to", &fresh, &planar, &nonplanar]),
        "append of mixed inputs",
        "both families",
    );
    // With an explicit family, an input of the other family is refused as well.
    assert_failure(
        &run(&[
            &"append",
            &"--family",
            &"nonplanar",
            &"--to",
            &fresh,
            &planar,
            &nonplanar,
        ]),
        "append with an explicit family",
        "expected a nonplanar bank",
    );
    assert!(!fresh.exists());
}

/// `thin` refuses a selection that leaves cells empty, and checks the size of its output
/// before writing anything.
#[test]
fn thin_checks_cells_and_budget_before_writing() {
    let scratch = Scratch::new("thin");
    let all = bank_of(&groups(82, 60), &FAMILIES, 200, 15);
    let input: Vec<PathBuf> = FAMILIES
        .iter()
        .map(|&family| {
            let path = scratch.file(&format!("input_{}.pphj", family_name(family)));
            all.save(family, &path).unwrap();
            path
        })
        .collect();
    // Seeds: more accurate records of a few groups, which are selected whatever the
    // limits.
    let seeds = bank_of(&groups(82, 60)[..6], &FAMILIES, 300, 20);
    let seed_files: Vec<PathBuf> = FAMILIES
        .iter()
        .map(|&family| {
            let path = scratch.file(&format!("seeds_{}.pphj", family_name(family)));
            seeds.save(family, &path).unwrap();
            path
        })
        .collect();
    let output_dir = scratch.file("out");
    let output = run(&[
        &"thin",
        &"--input",
        &input[0],
        &input[1],
        &"--max-groups",
        &"2",
        &"--output-dir",
        &output_dir,
    ]);
    assert_failure(&output, "thin leaving cells empty", "populated cells");
    assert!(!output_dir.exists());
    // Forced seed groups exceed a small budget: refused before writing.
    let output = run(&[
        &"thin",
        &"--input",
        &input[0],
        &input[1],
        &"--seeds",
        &seed_files[0],
        &seed_files[1],
        &"--max-bytes",
        &"20000",
        &"--allow-uncovered",
        &"--output-dir",
        &output_dir,
    ]);
    assert_failure(&output, "thin over budget", "nothing was written");
    assert!(!output_dir.exists());
    // Within limits it writes both files.
    let output = run(&[
        &"thin",
        &"--input",
        &input[0],
        &input[1],
        &"--max-groups",
        &"20",
        &"--threads",
        &"2",
        &"--output-dir",
        &output_dir,
    ]);
    assert_success(&output, "thin within limits");
    for family in FAMILIES {
        PointBank::verify_file(
            output_dir.join(format!("{}.pphj", family_name(family))),
            true,
        )
        .unwrap();
    }
}

/// Bank growth in practice: several processes append to one shared file at the same time
/// while others load and verify it; every process succeeds, and merging the shared file
/// or the job files gives the same deduplicated bank, with the most accurate record at
/// every point. A compaction of the shared file gives the same file again.
#[test]
fn concurrent_appends_from_processes_and_a_final_merge() {
    let scratch = Scratch::new("growth");
    let family = Family::Planar;
    let all_groups = groups(83, 4 + 6 * 3);
    let shared_groups = &all_groups[..4];
    let jobs_dir = scratch.file("jobs");
    std::fs::create_dir_all(&jobs_dir).unwrap();
    let mut job_files = Vec::new();
    let expected = PointBank::new();
    for job in 0..6usize {
        // Every job holds the shared points (job k with 14 + k digits) and three groups
        // of its own.
        let bank = bank_of(shared_groups, &[family], 1000 * job as u64, 14 + job as u32);
        let own = &all_groups[4 + 3 * job..7 + 3 * job];
        bank.extend(&bank_of(own, &[family], 50_000 + 1000 * job as u64, 15))
            .unwrap();
        let path = jobs_dir.join(format!("job_{job}.pphj"));
        bank.save(family, &path).unwrap();
        expected.extend(&bank).unwrap();
        job_files.push(path);
    }
    assert_eq!(expected.len(family), 16 + 72);

    let shared = scratch.file("shared.pphj");
    assert_success(
        &run(&[&"append", &"--to", &shared, &job_files[0]]),
        "initial append",
    );
    std::thread::scope(|scope| {
        let mut appenders = Vec::new();
        for wave in 0..2 {
            for job in 0..6 {
                let file = if wave == 0 {
                    job_files[job].clone()
                } else {
                    job_files[5 - job].clone()
                };
                let shared = shared.clone();
                appenders.push(scope.spawn(move || run(&[&"append", &"--to", &shared, &file])));
            }
        }
        let mut readers = Vec::new();
        for reader in 0..3 {
            let shared = shared.clone();
            readers.push(scope.spawn(move || {
                let mut outputs = Vec::new();
                for round in 0..8 {
                    outputs.push(if (round + reader) % 2 == 0 {
                        run(&[&"info", &"--json", &shared])
                    } else {
                        run(&[&"verify", &"--shallow", &shared])
                    });
                }
                outputs
            }));
        }
        for appender in appenders {
            assert_success(&appender.join().unwrap(), "concurrent append");
        }
        for reader in readers {
            for output in reader.join().unwrap() {
                assert_success(&output, "concurrent load or verification");
                assert!(
                    output.stderr.is_empty(),
                    "{}",
                    String::from_utf8_lossy(&output.stderr)
                );
                let text = String::from_utf8_lossy(&output.stdout);
                assert!(!text.contains("\"sealed\": false"), "{text}");
            }
        }
    });
    assert_success(
        &run(&[&"verify", &shared]),
        "full verification of the shared file",
    );

    // Merge the shared file, the job files, and the directory of job files.
    let merged_shared = scratch.file("merged_shared.pphj");
    let merged_jobs = scratch.file("merged_jobs.pphj");
    let merged_dir = scratch.file("merged_dir.pphj");
    assert_success(
        &run(&[&"merge", &shared, &"--output", &merged_shared]),
        "merge shared",
    );
    let mut arguments: Vec<&dyn AsRef<std::ffi::OsStr>> = vec![&"merge"];
    for file in &job_files {
        arguments.push(file);
    }
    arguments.push(&"--output");
    arguments.push(&merged_jobs);
    assert_success(&run(&arguments), "merge jobs");
    assert_success(
        &run(&[&"merge", &jobs_dir, &"--output", &merged_dir]),
        "merge directory",
    );
    let reference = std::fs::read(&merged_shared).unwrap();
    assert_eq!(std::fs::read(&merged_jobs).unwrap(), reference);
    assert_eq!(std::fs::read(&merged_dir).unwrap(), reference);
    let direct = scratch.file("direct.pphj");
    expected.save(family, &direct).unwrap();
    assert_eq!(std::fs::read(&direct).unwrap(), reference);
    // Every shared point carries the record of the most accurate job.
    let merged = PointBank::open(&merged_shared).unwrap();
    assert_eq!(merged.len(family), 88);
    let best = bank_of(shared_groups, &[family], 5000, 19);
    for info in best.infos(family) {
        let stored = merged.record(&info).unwrap().unwrap();
        assert_eq!(stored.verified_digits, 19);
        assert!(records_identical(
            &stored,
            &best.record(&info).unwrap().unwrap()
        ));
    }
    // Compacting the shared file in place gives the merged file.
    assert_success(&run(&[&"compact", &shared]), "compact");
    assert_eq!(std::fs::read(&shared).unwrap(), reference);
}

/// An append killed at an arbitrary moment never spoils the file for later processes:
/// it loads (sealed, or by scanning), the next append repairs it, and the records that
/// were in the file before are all still there.
#[test]
fn appends_killed_at_any_moment_leave_a_usable_file() {
    let scratch = Scratch::new("kill");
    let family = Family::Nonplanar;
    let base = bank_of(&groups(84, 3), &[family], 7000, 15);
    let base_file = scratch.file("base.pphj");
    base.save(family, &base_file).unwrap();
    let big = bank_of(&groups(85, 800), &[family], 8000, 15);
    let big_file = scratch.file("big.pphj");
    big.save(family, &big_file).unwrap();
    let extra = bank_of(&groups(86, 2), &[family], 9000, 15);
    let extra_file = scratch.file("extra.pphj");
    extra.save(family, &extra_file).unwrap();
    // The duration of a complete append, to aim the kills at its writing phase.
    let timing = scratch.file("timing.pphj");
    std::fs::copy(&base_file, &timing).unwrap();
    let started = std::time::Instant::now();
    assert_success(
        &run(&[&"append", &"--to", &timing, &big_file]),
        "timed append",
    );
    let full = started.elapsed();
    let mut unsealed = 0;
    let fractions = [0.2, 0.4, 0.55, 0.7, 0.8, 0.9, 0.95, 1.1];
    for (attempt, fraction) in fractions.into_iter().enumerate() {
        let victim = scratch.file(&format!("victim_{attempt}.pphj"));
        std::fs::copy(&base_file, &victim).unwrap();
        let mut child = Command::new(program())
            .args(["append", "--to"])
            .arg(&victim)
            .arg(&big_file)
            .env_remove(pp_hj::cache::BANK_DIR_VARIABLE)
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        std::thread::sleep(full.mul_f64(fraction));
        // The process may have finished already; killing it is then a no-op, and the
        // file must be sealed.
        let _ = child.kill();
        child.wait().unwrap();
        let info = run(&[&"info", &"--json", &victim]);
        assert_success(&info, "info after a killed append");
        if String::from_utf8_lossy(&info.stdout).contains("\"sealed\": false") {
            unsealed += 1;
        }
        let loaded = PointBank::open(&victim).unwrap();
        for record_info in base.infos(family) {
            let stored = loaded.record(&record_info).unwrap().unwrap();
            assert!(records_identical(
                &stored,
                &base.record(&record_info).unwrap().unwrap()
            ));
        }
        assert_success(
            &run(&[&"append", &"--to", &victim, &extra_file]),
            "append after a kill",
        );
        assert_success(&run(&[&"verify", &victim]), "verification after the repair");
    }
    eprintln!(
        "{unsealed} of {} killed appends left the file unsealed (a complete append took {full:?})",
        fractions.len()
    );
}

/// Whether `unshare -rm` can mount an empty tmpfs over `root` in a private mount
/// namespace, so that nothing below `root` is visible to a program run inside it.
fn unshare_hides(root: &Path) -> bool {
    let script = format!(
        "mount -t tmpfs none '{}' && test -z \"$(ls -A '{}')\"",
        root.display(),
        root.display()
    );
    Command::new("unshare")
        .args(["-rm", "sh", "-c", &script])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .is_ok_and(|status| status.success())
}

/// The embedded shipped bank: a copy of the program in another directory, with
/// `PP_HJ_CACHE_DIR` pointing to an empty directory, loads exactly the records of
/// `data/cache`, embedded byte for byte, while the source tree is unavailable.
///
/// The tree is hidden physically where `unshare -rm` works: the program runs in a
/// private mount namespace with an empty tmpfs mounted over the repository root. Where
/// it does not, `strace` (if available) checks that the program opens no path inside the
/// repository. The test output says which method ran.
#[test]
fn the_embedded_bank_works_without_the_source_tree() {
    let scratch = Scratch::new("embedded");
    let copy = scratch.file("pp_hj_cache");
    std::fs::copy(program(), &copy).unwrap();
    let empty = scratch.file("empty");
    std::fs::create_dir_all(&empty).unwrap();
    let root = repository("").canonicalize().unwrap();
    assert!(
        !scratch.0.starts_with(&root),
        "the scratch directory must lie outside the repository"
    );
    let hidden = unshare_hides(&root);
    let output = if hidden {
        // The tmpfs hides the repository from the program and from nothing else; the
        // check inside the namespace proves that the repository is empty there.
        let script = format!(
            "mount -t tmpfs none '{root}' && test -z \"$(ls -A '{root}')\" && exec '{program}' defaults --json",
            root = root.display(),
            program = copy.display()
        );
        Command::new("unshare")
            .args(["-rm", "sh", "-c", &script])
            .current_dir(&scratch.0)
            .env(pp_hj::cache::BANK_DIR_VARIABLE, &empty)
            .output()
            .unwrap()
    } else {
        Command::new(&copy)
            .args(["defaults", "--json"])
            .current_dir(&scratch.0)
            .env(pp_hj::cache::BANK_DIR_VARIABLE, &empty)
            .output()
            .unwrap()
    };
    assert_success(&output, "defaults from a copied program");
    let document: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(document["embedded_bank"], true);
    let sources: Vec<&str> = document["sources"]
        .as_array()
        .unwrap()
        .iter()
        .map(|source| source["source"].as_str().unwrap())
        .collect();
    assert_eq!(
        sources,
        [
            "embedded:data/cache/planar.pphj",
            "embedded:data/cache/nonplanar.pphj"
        ]
    );
    let shipped = PointBank::new();
    for family in FAMILIES {
        shipped
            .load(repository(&format!(
                "data/cache/{}.pphj",
                family_name(family)
            )))
            .unwrap();
    }
    for (index, family) in FAMILIES.into_iter().enumerate() {
        let entry = &document["families"][index];
        assert_eq!(entry["family"], family_name(family));
        assert_eq!(entry["records"], shipped.len(family));
        assert_eq!(
            entry["content_digest"],
            content_digest(&shipped, family).as_str()
        );
    }
    for entry in document["embedded_files"].as_array().unwrap() {
        let name = entry["file"].as_str().unwrap();
        let bytes = std::fs::read(repository(&format!("data/cache/{name}"))).unwrap();
        assert_eq!(entry["bytes"], bytes.len());
        assert_eq!(entry["sha256"], hex(&sha2::Sha256::digest(&bytes)).as_str());
    }
    if hidden {
        eprintln!(
            "method: unshare -rm with an empty tmpfs over {} (the source tree was physically hidden)",
            root.display()
        );
        return;
    }

    let strace_works = Command::new("strace")
        .arg("-V")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .is_ok_and(|status| status.success());
    if !strace_works {
        eprintln!(
            "method: copied program only; neither unshare nor strace works here, so the source \
             tree could not be hidden and file accesses were not checked"
        );
        return;
    }
    eprintln!(
        "method: strace (unshare -rm is not available): no path inside the repository may be opened"
    );
    let trace = scratch.file("trace.txt");
    let output = Command::new("strace")
        .args(["-f", "-e", "trace=%file", "-o"])
        .arg(&trace)
        .arg(&copy)
        .args(["defaults", "--json"])
        .current_dir(&scratch.0)
        .env(pp_hj::cache::BANK_DIR_VARIABLE, &empty)
        .output()
        .unwrap();
    assert_success(&output, "defaults under strace");
    let root = root.to_string_lossy();
    let text = std::fs::read_to_string(&trace).unwrap();
    assert!(text.lines().count() > 10, "the trace is empty");
    let touched: Vec<&str> = text.lines().filter(|line| line.contains(&*root)).collect();
    assert!(
        touched.is_empty(),
        "the program touched the source tree: {touched:?}"
    );
}

/// The lookup order of the default banks, through the environment of a child process:
/// explicit paths, then `PP_HJ_CACHE_DIR`, then the embedded bank; the more accurate
/// record wins; a variable that names no directory is an error.
#[test]
fn default_lookup_order_through_the_environment() {
    let scratch = Scratch::new("lookup");
    let shipped = PointBank::new();
    pp_hj::cache::load_embedded(&shipped).unwrap();
    let info = shipped
        .infos(Family::Nonplanar)
        .into_iter()
        .find(|info| info.verified_digits == 24)
        .unwrap();
    let mut improved = (*shipped.record(&info).unwrap().unwrap()).clone();
    for error in improved.errors.iter_mut().flatten() {
        *error = Float::with_val(53, 0);
    }
    improved.verified_digits = 32;
    improved.provenance = "improved in the cache directory".into();
    let grown = PointBank::new();
    grown.insert_record(&improved).unwrap();
    let directory = scratch.file("cache");
    std::fs::create_dir_all(&directory).unwrap();
    grown
        .save(Family::Nonplanar, directory.join("grown_nonplanar.pphj"))
        .unwrap();
    let explicit = scratch.file("explicit.pphj");
    bank_of(&groups(87, 1), &[Family::Planar], 11_000, 15)
        .save(Family::Planar, &explicit)
        .unwrap();

    let output = Command::new(program())
        .arg("defaults")
        .arg("--json")
        .arg(&explicit)
        .env(pp_hj::cache::BANK_DIR_VARIABLE, &directory)
        .output()
        .unwrap();
    assert_success(&output, "defaults with a cache directory");
    let document: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let sources = document["sources"].as_array().unwrap();
    let labels: Vec<&str> = sources
        .iter()
        .map(|source| source["source"].as_str().unwrap())
        .collect();
    assert_eq!(labels.len(), 4, "{labels:?}");
    assert!(labels[0].ends_with("explicit.pphj"));
    assert!(labels[1].ends_with("grown_nonplanar.pphj"));
    assert_eq!(labels[2], "embedded:data/cache/planar.pphj");
    assert_eq!(labels[3], "embedded:data/cache/nonplanar.pphj");
    // The embedded copy of the improved record is not better.
    assert_eq!(sources[3]["kept"], 1);
    assert_eq!(
        document["families"][1]["records"],
        shipped.len(Family::Nonplanar)
    );
    assert_eq!(
        document["families"][0]["records"],
        shipped.len(Family::Planar) + 4
    );

    let output = Command::new(program())
        .arg("defaults")
        .env(pp_hj::cache::BANK_DIR_VARIABLE, &explicit)
        .output()
        .unwrap();
    assert_failure(
        &output,
        "defaults with a file as cache directory",
        "is not a directory",
    );
}

/// The hosting bundle round trip on small banks: compress, write the manifest, verify
/// the compressed files, unpack, verify the banks, load them; damaged or unknown files
/// are refused.
#[test]
fn hosting_bundle_round_trip() {
    let scratch = Scratch::new("hosting");
    let source = scratch.file("source");
    let hosted = scratch.file("hosted");
    let unpacked = scratch.file("unpacked");
    for directory in [&source, &hosted] {
        std::fs::create_dir_all(directory).unwrap();
    }
    let bank = bank_of(&groups(88, 5), &FAMILIES, 12_000, 15);
    let mut banks = Vec::new();
    let mut compressed = Vec::new();
    let mut conversions = Vec::new();
    for family in FAMILIES {
        let name = format!("{}-full.pphj", family_name(family));
        let path = source.join(&name);
        bank.save(family, &path).unwrap();
        let gz = hosted.join(format!("{name}.gz"));
        manifest::gzip_file(&path, &gz).unwrap();
        let conversion = source.join(format!("conversion_{}.json", family_name(family)));
        std::fs::write(&conversion, "{\"tool\": \"test\"}").unwrap();
        banks.push(path);
        compressed.push(gz);
        conversions.push(conversion);
    }
    let manifest_path = scratch.file("MANIFEST.json");
    let output = run(&[
        &"manifest",
        &"--bank",
        &banks[0],
        &banks[1],
        &"--compressed",
        &compressed[0],
        &compressed[1],
        &"--conversion",
        &conversions[0],
        &conversions[1],
        &"--description",
        &"test bundle",
        &"--output",
        &manifest_path,
    ]);
    assert_success(&output, "manifest");
    let parsed = manifest::read_manifest(&manifest_path).unwrap();
    assert_eq!(parsed.files.len(), 2);
    assert_eq!(parsed.files[0].records, 20);
    assert_eq!(parsed.files[0].conversion["tool"], "test");

    assert_success(
        &run(&[
            &"verify",
            &"--manifest",
            &manifest_path,
            &compressed[0],
            &compressed[1],
        ]),
        "verify compressed",
    );
    assert_success(
        &run(&[
            &"unpack",
            &"--manifest",
            &manifest_path,
            &compressed[0],
            &compressed[1],
            &"--output-dir",
            &unpacked,
        ]),
        "unpack",
    );
    for (family, original) in FAMILIES.into_iter().zip(&banks) {
        let name = format!("{}-full.pphj", family_name(family));
        let restored = unpacked.join(&name);
        assert_eq!(
            std::fs::read(&restored).unwrap(),
            std::fs::read(original).unwrap()
        );
        assert_success(
            &run(&[&"verify", &"--manifest", &manifest_path, &restored]),
            "verify unpacked",
        );
        let verified = manifest::verify_download(&parsed, &restored, true).unwrap();
        assert_eq!(verified.kind, DownloadKind::Bank);
        let loaded = PointBank::open(&restored).unwrap();
        assert_eq!(
            content_digest(&loaded, family),
            content_digest(&bank, family)
        );
    }

    // A damaged download, a renamed file and a truncated bank are refused.
    let damaged = scratch.file("damaged");
    std::fs::create_dir_all(&damaged).unwrap();
    let mut bytes = std::fs::read(&compressed[0]).unwrap();
    let middle = bytes.len() / 2;
    bytes[middle] ^= 0x01;
    let bad_gz = damaged.join("planar-full.pphj.gz");
    std::fs::write(&bad_gz, &bytes).unwrap();
    assert_failure(
        &run(&[&"verify", &"--manifest", &manifest_path, &bad_gz]),
        "verify damaged",
        "SHA-256",
    );
    let renamed = damaged.join("other.pphj.gz");
    std::fs::copy(&compressed[0], &renamed).unwrap();
    assert_failure(
        &run(&[&"verify", &"--manifest", &manifest_path, &renamed]),
        "verify renamed",
        "lists no file",
    );
    let truncated = damaged.join("nonplanar-full.pphj");
    let original = std::fs::read(&banks[1]).unwrap();
    std::fs::write(&truncated, &original[..original.len() - 1]).unwrap();
    assert_failure(
        &run(&[&"verify", &"--manifest", &manifest_path, &truncated]),
        "verify truncated",
        "size",
    );
    assert!(matches!(
        manifest::unpack(&parsed, &bad_gz, &damaged),
        Err(pp_hj::Error::Cache(_))
    ));
    // A manifest for another system is refused.
    let foreign = scratch.file("foreign.json");
    std::fs::write(
        &foreign,
        std::fs::read_to_string(&manifest_path)
            .unwrap()
            .replace(pp_hj::cache::PLANAR_FINGERPRINT, &"0".repeat(64)),
    )
    .unwrap();
    assert!(matches!(
        manifest::read_manifest(&foreign),
        Err(pp_hj::Error::Cache(_))
    ));
}

/// The manifest of the full grid in `data/cache` describes the two converted banks.
#[test]
fn the_grid_manifest_describes_the_full_grid() {
    let parsed = manifest::read_manifest(repository("data/cache/GRID_MANIFEST.json")).unwrap();
    assert_eq!(parsed.compression, "gzip");
    let expected = [
        ("planar-full.pphj", "planar", 32_689, 16_392, 169_015_847u64),
        (
            "nonplanar-full.pphj",
            "nonplanar",
            32_687,
            16_390,
            226_319_868,
        ),
    ];
    assert_eq!(parsed.files.len(), 2);
    for (entry, (name, family, records, w, bytes)) in parsed.files.iter().zip(expected) {
        assert_eq!(entry.name, name);
        assert_eq!(entry.compressed_name, format!("{name}.gz"));
        assert_eq!(entry.family, family);
        assert_eq!(entry.records, records);
        assert_eq!(entry.record_frames, records);
        assert_eq!(entry.bytes, bytes);
        assert_eq!(entry.records_by_boson["W"], w);
        assert_eq!(entry.records_by_boson["Z"], 16_296);
        assert_eq!(entry.records_by_verified_digits["24"], records);
        assert!(entry.compressed_bytes < entry.bytes);
        assert_eq!(entry.conversion["tool"], "pp_hj_cache convert-grid");
        for text in entry.provenance.keys() {
            assert!(text.starts_with("Boundary grid of the higgsew Mathematica implementation"));
        }
    }
}

#[test]
#[ignore = "needs the hosted files and the full grid; set PPHJ_HOSTING_DIR and PPHJ_FULL_GRID"]
fn hosted_files_match_the_grid_manifest() {
    let parsed = manifest::read_manifest(repository("data/cache/GRID_MANIFEST.json")).unwrap();
    let hosting =
        PathBuf::from(std::env::var_os("PPHJ_HOSTING_DIR").expect("set PPHJ_HOSTING_DIR"));
    let banks = PathBuf::from(std::env::var_os("PPHJ_FULL_GRID").expect("set PPHJ_FULL_GRID"));
    for entry in &parsed.files {
        let compressed =
            manifest::verify_download(&parsed, hosting.join(&entry.compressed_name), false)
                .unwrap();
        assert_eq!(compressed.kind, DownloadKind::Compressed);
        let bank = manifest::verify_download(&parsed, banks.join(&entry.name), true).unwrap();
        assert_eq!(bank.kind, DownloadKind::Bank);
    }
}
