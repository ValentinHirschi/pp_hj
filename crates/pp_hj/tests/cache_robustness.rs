//! Regression tests for the robustness defects found by the verification of the point
//! bank: loads racing with appends, reads past the end of a file, concurrent saves to one
//! path, interrupted appends, unbounded accuracy claims, thinning that leaves cells
//! empty, unbounded thread pools, and the root-sheet rule. Also the loading of banks
//! from memory and the embedded shipped bank.

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};

use pp_hj::Error;
use pp_hj::cache::legacy::{legacy_b_w, legacy_b_z, physical_root_sheets};
use pp_hj::cache::thin::{self, CrossingGroup, ThinOptions};
use pp_hj::cache::{FAMILIES, MAX_VERIFIED_DIGITS, PointBank, family_name, records_identical};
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

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }
}

/// A scratch directory that is removed when the value is dropped.
struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "pp_hj-cache-robust-{name}-{}-{}",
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

fn exact(value: f64) -> Rational {
    Rational::try_from(value).expect("finite double")
}

/// A physical point `(s, t, u)` with `s - b = 10^x` and a random scattering angle.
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

/// A record with pseudo-random values that satisfies its own accuracy claim.
fn synthetic_record(
    family: Family,
    point: [Rational; 3],
    seed: u64,
    digits: u32,
) -> BoundaryRecord {
    let mut rng = Rng(seed);
    let error = 10f64.powi(-(digits as i32) - 1);
    let mut coefficients = Vec::new();
    let mut errors = Vec::new();
    for _ in 0..5 {
        let mut row = Vec::new();
        let mut row_errors = Vec::new();
        for _ in 0..family.dimension() {
            let scale = 10f64.powi(rng.below(7) as i32 - 3);
            let (re, im) = (scale * (rng.unit() - 0.5), scale * (rng.unit() - 0.5));
            row_errors.push(Float::with_val(53, error));
            row.push(Complex::new(
                Float::with_val(64, re),
                Float::with_val(64, im),
            ));
        }
        coefficients.push(row);
        errors.push(row_errors);
    }
    BoundaryRecord {
        family,
        root_sheets: physical_root_sheets(family, &point),
        point,
        coefficients,
        errors,
        verified_digits: digits,
        provenance: format!("robustness test record, variant {}", seed % 3),
    }
}

/// `count` physical points alternating between the two bosons.
fn synthetic_groups(seed: u64, count: usize) -> Vec<CrossingGroup> {
    let mut rng = Rng(seed);
    (0..count)
        .map(|index| {
            let b = if index % 2 == 0 {
                legacy_b_w()
            } else {
                legacy_b_z()
            };
            physical_point(&mut rng, &b)
        })
        .collect()
}

/// A bank with the four crossings of every group in the given families.
fn bank_of(groups: &[CrossingGroup], families: &[Family], seed: u64, digits: u32) -> PointBank {
    let bank = PointBank::new();
    for (index, group) in groups.iter().enumerate() {
        for (crossing, point) in group.crossings().into_iter().enumerate() {
            for &family in families {
                let record = synthetic_record(
                    family,
                    point.clone(),
                    seed + (8 * index + crossing) as u64,
                    digits,
                );
                bank.insert_record(&record).unwrap();
            }
        }
    }
    bank
}

/// Every record of `bank` for `family`, decoded.
fn all_records(bank: &PointBank, family: Family) -> Vec<Arc<BoundaryRecord>> {
    bank.infos(family)
        .iter()
        .map(|info| bank.record(info).unwrap().unwrap())
        .collect()
}

fn footer_offset(bytes: &[u8]) -> usize {
    u64::from_le_bytes(
        bytes[bytes.len() - 48..bytes.len() - 40]
            .try_into()
            .unwrap(),
    ) as usize
}

/// Major defect: a load or a verification racing with an append on another handle
/// failed about half of the time. With the reader-side shared lock none fails, and every
/// load sees one of the sealed states the appender produced.
#[test]
fn loads_never_fail_while_another_handle_appends() {
    let scratch = Scratch::new("race");
    let path = scratch.file("shared.pphj");
    let family = Family::Planar;
    let groups = synthetic_groups(71, 80);
    bank_of(&groups[..2], &[family], 100, 15)
        .append(family, &path)
        .unwrap();
    let done = AtomicBool::new(false);
    let loads = AtomicUsize::new(0);
    let failures: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        scope.spawn(|| {
            // 78 appends of one more group each: 4 new records per append.
            for count in 3..=groups.len() {
                bank_of(&groups[..count], &[family], 100, 15)
                    .append(family, &path)
                    .unwrap();
            }
            done.store(true, Ordering::SeqCst);
        });
        for reader in 0..4 {
            let (done, loads, failures, path) = (&done, &loads, &failures, &path);
            scope.spawn(move || {
                let mut previous = 0;
                while !done.load(Ordering::SeqCst) {
                    let outcome = if reader == 3 {
                        PointBank::verify_file(path, false).map(|report| report.record_frames)
                    } else {
                        let bank = PointBank::new();
                        bank.load(path).and_then(|report| {
                            if report.damage.is_some() {
                                return Err(Error::Cache(format!(
                                    "load saw an unsealed file: {:?}",
                                    report.damage
                                )));
                            }
                            // Lazy payloads stay readable after later appends.
                            for info in bank.infos(family).iter().take(3) {
                                bank.record(info)?;
                            }
                            Ok(report.records_in_file)
                        })
                    };
                    loads.fetch_add(1, Ordering::Relaxed);
                    match outcome {
                        Ok(frames) if frames % 4 == 0 && frames >= previous => previous = frames,
                        Ok(frames) => failures
                            .lock()
                            .unwrap()
                            .push(format!("reader {reader}: {frames} frames after {previous}")),
                        Err(error) => failures
                            .lock()
                            .unwrap()
                            .push(format!("reader {reader}: {error}")),
                    }
                }
            });
        }
    });
    let failures = failures.into_inner().unwrap();
    let loads = loads.into_inner();
    eprintln!("{loads} loads and verifications during 78 appends");
    assert!(loads > 20, "only {loads} loads overlapped the appends");
    assert!(
        failures.is_empty(),
        "{} of {loads} failed, first: {}",
        failures.len(),
        failures[0]
    );
    let report = PointBank::verify_file(&path, true).unwrap();
    assert_eq!(report.record_frames, 4 * groups.len());
}

/// A read past the end of a bank (a file truncated after it was loaded) is a cache
/// error, not an I/O error.
#[test]
fn reads_past_the_end_are_cache_errors() {
    let scratch = Scratch::new("eof");
    let path = scratch.file("planar.pphj");
    let family = Family::Planar;
    let bank = bank_of(&synthetic_groups(72, 2), &[family], 200, 15);
    bank.save(family, &path).unwrap();
    let loaded = PointBank::new();
    loaded.load(&path).unwrap();
    let infos = loaded.infos(family);
    std::fs::OpenOptions::new()
        .write(true)
        .open(&path)
        .unwrap()
        .set_len(200)
        .unwrap();
    let last = infos.iter().max_by_key(|info| info.stored_bytes).unwrap();
    match loaded.record(last) {
        Err(Error::Cache(message)) => {
            assert!(message.contains("unexpected end"), "{message}")
        }
        other => panic!(
            "expected a cache error, got {:?}",
            other.map(|r| r.is_some())
        ),
    }
    // The same for a bank in memory.
    let bytes = {
        bank.save(family, &path).unwrap();
        std::fs::read(&path).unwrap()
    };
    let shared: Arc<[u8]> = Arc::from(bytes.clone());
    let from_memory = PointBank::new();
    from_memory.load_shared(shared, "memory").unwrap();
    assert_eq!(from_memory.len(family), 8);
    match PointBank::verify_bytes(&bytes[..bytes.len() - 1], false) {
        Err(Error::Cache(_)) => {}
        other => panic!(
            "truncated buffer accepted: {:?}",
            other.map(|r| r.record_frames)
        ),
    }
}

/// Concurrent saves to one path from threads of one process collided on the temporary
/// name. Now every save succeeds, a reader never sees an incomplete file, and no
/// temporary file is left behind.
#[test]
fn concurrent_saves_to_one_path_never_expose_a_partial_file() {
    let scratch = Scratch::new("saves");
    let path = scratch.file("planar.pphj");
    let family = Family::Planar;
    let groups = synthetic_groups(73, 12);
    let banks: Vec<PointBank> = (0..6)
        .map(|k| bank_of(&groups[..6 + k], &[family], 300, 15))
        .collect();
    banks[0].save(family, &path).unwrap();
    let done = AtomicBool::new(false);
    let reads = AtomicUsize::new(0);
    let bad_reads: std::sync::Mutex<Vec<String>> = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|scope| {
        let writers: Vec<_> = banks
            .iter()
            .map(|bank| {
                let path = &path;
                scope.spawn(move || {
                    for _ in 0..40 {
                        bank.save(family, path).unwrap();
                    }
                })
            })
            .collect();
        scope.spawn(|| {
            while !done.load(Ordering::SeqCst) {
                reads.fetch_add(1, Ordering::Relaxed);
                match std::fs::read(&path) {
                    Ok(bytes) => {
                        if let Err(error) = PointBank::verify_bytes(&bytes, false) {
                            bad_reads.lock().unwrap().push(error.to_string());
                        }
                    }
                    Err(error) => bad_reads.lock().unwrap().push(error.to_string()),
                }
            }
        });
        for writer in writers {
            writer.join().unwrap();
        }
        done.store(true, Ordering::SeqCst);
    });
    let bad_reads = bad_reads.into_inner().unwrap();
    assert!(
        bad_reads.is_empty(),
        "{} of {} reads saw a broken file, first: {}",
        bad_reads.len(),
        reads.load(Ordering::Relaxed),
        bad_reads[0]
    );
    let leftovers: Vec<String> = std::fs::read_dir(&scratch.0)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|name| name != "planar.pphj")
        .collect();
    assert!(leftovers.is_empty(), "left behind: {leftovers:?}");
    PointBank::verify_file(&path, true).unwrap();
}

/// An append killed in the middle (simulated by truncating a file after its previous
/// footer) no longer locks every later job out: loads read the complete frames, the next
/// append repairs the file, and compaction works on it as well.
#[test]
fn an_interrupted_append_is_recovered_automatically() {
    let scratch = Scratch::new("killed");
    let path = scratch.file("planar.pphj");
    let family = Family::Planar;
    let groups = synthetic_groups(74, 6);
    let first = bank_of(&groups[..2], &[family], 400, 15);
    first.append(family, &path).unwrap();
    let sealed = std::fs::read(&path).unwrap();
    let old_footer = footer_offset(&sealed);
    let second = bank_of(&groups[..4], &[family], 400, 15);
    second.append(family, &path).unwrap();
    let grown = std::fs::read(&path).unwrap();
    let new_footer = footer_offset(&grown);
    assert!(new_footer > old_footer + 200);

    // Killed while writing frames: the old footer is gone, the last frame is partial.
    for cut in [new_footer - 150, grown.len() - 10] {
        std::fs::write(&path, &grown[..cut]).unwrap();
        assert!(matches!(
            PointBank::verify_file(&path, false),
            Err(Error::Cache(_))
        ));
        let loaded = PointBank::new();
        let report = loaded.load(&path).unwrap();
        let damage = report.damage.clone().expect("an unsealed file is reported");
        assert!(damage.contains("not sealed"), "{damage}");
        assert!(report.added >= 8);
        for info in loaded.infos(family) {
            let record = loaded.record(&info).unwrap().unwrap();
            let original = second.record(&info).unwrap().unwrap();
            assert!(records_identical(&record, &original));
        }
        // The next append repairs the file and adds what it lacks.
        let third = bank_of(&groups, &[family], 400, 15);
        let appended = third.append(family, &path).unwrap();
        assert!(appended.repaired.is_some());
        let verified = PointBank::verify_file(&path, true).unwrap();
        assert_eq!(verified.live_records, 24);
        let reloaded = PointBank::new();
        let report = reloaded.load(&path).unwrap();
        assert!(report.damage.is_none());
        for (a, b) in all_records(&reloaded, family)
            .iter()
            .zip(all_records(&third, family).iter())
        {
            assert!(records_identical(a, b));
        }
    }

    // An append with nothing to add still reseals an unsealed file.
    std::fs::write(&path, &grown[..grown.len() - 1]).unwrap();
    let idle = second.append(family, &path).unwrap();
    assert_eq!(idle.appended, 0);
    assert!(idle.repaired.is_some());
    PointBank::verify_file(&path, true).unwrap();

    // Compaction of an unsealed file writes the same file as a save of its records.
    std::fs::write(&path, &grown[..grown.len() - 1]).unwrap();
    let compacted = PointBank::compact_file(&path).unwrap();
    assert!(compacted.damage.is_some());
    assert_eq!(compacted.records, 16);
    let direct = scratch.file("direct.pphj");
    second.save(family, &direct).unwrap();
    assert_eq!(
        std::fs::read(&path).unwrap(),
        std::fs::read(&direct).unwrap()
    );
}

/// Superseded frames are dropped by compaction, and an appender that waited for the lock
/// of the file being compacted continues with the new file.
#[test]
fn compaction_drops_superseded_frames_and_keeps_concurrent_appends() {
    let scratch = Scratch::new("compact");
    let path = scratch.file("planar.pphj");
    let family = Family::Planar;
    let groups = synthetic_groups(75, 20);
    bank_of(&groups[..4], &[family], 500, 14)
        .append(family, &path)
        .unwrap();
    // More accurate records at the same points: the old frames become dead weight.
    let better = bank_of(&groups[..4], &[family], 600, 16);
    better.append(family, &path).unwrap();
    assert_eq!(
        PointBank::verify_file(&path, false).unwrap().record_frames,
        32
    );
    let report = PointBank::compact_file(&path).unwrap();
    assert_eq!((report.frames_before, report.records), (32, 16));
    assert!(report.bytes.1 < report.bytes.0);
    let direct = scratch.file("direct.pphj");
    better.save(family, &direct).unwrap();
    assert_eq!(
        std::fs::read(&path).unwrap(),
        std::fs::read(&direct).unwrap()
    );

    // Appends and compactions interleaved from several threads lose nothing.
    std::thread::scope(|scope| {
        for k in 0..4 {
            let (groups, path) = (&groups, &path);
            scope.spawn(move || {
                let bank = bank_of(&groups[4 + 4 * k..8 + 4 * k], &[family], 700 + k as u64, 15);
                bank.append(family, path).unwrap();
            });
        }
        for _ in 0..3 {
            let path = &path;
            scope.spawn(move || {
                PointBank::compact_file(path).unwrap();
            });
        }
    });
    let verified = PointBank::verify_file(&path, true).unwrap();
    assert_eq!(verified.live_records, 4 * 20);
}

/// Accuracy claims are bounded: a record claiming more than the limit is refused at
/// once, and records at the limit are checked quickly.
#[test]
fn verified_digits_are_bounded() {
    let point = [exact(30.0), exact(-10.0), legacy_b_w()];
    let mut record = synthetic_record(Family::Planar, point, 1, 15);
    for error in record.errors.iter_mut().flatten() {
        *error = Float::with_val(53, 0);
    }
    let bank = PointBank::new();
    let started = std::time::Instant::now();
    for digits in [MAX_VERIFIED_DIGITS + 1, 30_000_000, u32::MAX] {
        record.verified_digits = digits;
        assert!(matches!(
            bank.insert_record(&record),
            Err(Error::InvalidInput(_))
        ));
    }
    record.verified_digits = MAX_VERIFIED_DIGITS;
    bank.insert_record(&record).unwrap();
    assert!(started.elapsed().as_secs_f64() < 2.0);
    assert_eq!(bank.len(Family::Planar), 1);
}

/// Thinning fails instead of writing a bank that leaves a populated cell empty, unless
/// that is explicitly allowed.
#[test]
fn thinning_refuses_to_leave_a_cell_empty() {
    let groups = synthetic_groups(76, 200);
    let bank = bank_of(&groups, &FAMILIES, 800, 15);
    for options in [
        ThinOptions {
            max_groups: Some(3),
            ..ThinOptions::default()
        },
        ThinOptions {
            max_bytes: Some(100_000),
            ..ThinOptions::default()
        },
    ] {
        match thin::plan(&bank, &options) {
            Err(Error::InvalidInput(message)) => {
                assert!(message.contains("populated cells"), "{message}")
            }
            other => panic!(
                "expected a refusal, got {:?}",
                other.map(|p| p.selected.len())
            ),
        }
        let allowed = thin::plan(
            &bank,
            &ThinOptions {
                allow_uncovered: true,
                ..options
            },
        )
        .unwrap();
        assert!(allowed.covering_radius.last().unwrap().is_infinite());
    }
    let enough = thin::plan(
        &bank,
        &ThinOptions {
            max_groups: Some(8),
            ..ThinOptions::default()
        },
    )
    .unwrap();
    assert_eq!(enough.selected.len(), 8);
    assert!(enough.covering_radius.last().unwrap().is_finite());
}

/// Coverage statistics run on a pool of the requested size and give the same result as
/// on one thread; zero threads are refused.
#[test]
fn coverage_takes_an_explicit_thread_count() {
    let groups = synthetic_groups(77, 120);
    let full = bank_of(&groups, &FAMILIES, 900, 15);
    let plan = thin::plan(
        &full,
        &ThinOptions {
            max_groups: Some(20),
            ..ThinOptions::default()
        },
    )
    .unwrap();
    let thinned = thin::apply(&full, &plan).unwrap();
    assert!(matches!(
        thin::coverage_with_threads(&full, &thinned, 0),
        Err(Error::InvalidInput(_))
    ));
    let one = thin::coverage_with_threads(&full, &thinned, 1).unwrap();
    let three = thin::coverage_with_threads(&full, &thinned, 3).unwrap();
    assert_eq!(one.log_distance, three.log_distance);
    assert_eq!(one.chambers.len(), three.chambers.len());
    for (a, b) in one.chambers.iter().zip(&three.chambers) {
        assert_eq!((a.records, a.retained), (b.records, b.retained));
        assert_eq!(a.distance, b.distance);
    }
}

/// The fixed radicand table of the converter gives the same physical root sheets as the
/// rule of the electroweak module, which is checked there against RustFlow's systems.
#[test]
fn legacy_and_electroweak_root_sheet_rules_agree() {
    let mut rng = Rng(78);
    let mut compared = 0;
    for _ in 0..2000 {
        let b = match rng.below(3) {
            0 => legacy_b_w(),
            1 => legacy_b_z(),
            _ => exact(4.0 * rng.unit()),
        };
        let group = physical_point(&mut rng, &b);
        for point in group.crossings() {
            for family in FAMILIES {
                if let Ok(expected) = pp_hj::ew::germ::physical_root_sheets(family, &point) {
                    assert_eq!(
                        physical_root_sheets(family, &point),
                        expected,
                        "{family:?} {point:?}"
                    );
                    compared += 1;
                }
            }
        }
    }
    assert!(compared > 15_000);
}

/// A bank loaded from a buffer equals the bank loaded from the file; the eager variant
/// checks every payload at once, the lazy ones when a record is first read.
#[test]
fn banks_load_from_memory() {
    let scratch = Scratch::new("memory");
    let family = Family::Nonplanar;
    let bank = bank_of(&synthetic_groups(79, 5), &[family], 1000, 15);
    let path = scratch.file("nonplanar.pphj");
    bank.save(family, &path).unwrap();
    let bytes = std::fs::read(&path).unwrap();
    let from_file = PointBank::open(&path).unwrap();
    let eager = PointBank::new();
    let report = eager.load_bytes(&bytes, "buffer").unwrap();
    assert_eq!(
        (report.added, report.path.clone()),
        (20, PathBuf::from("buffer"))
    );
    let lazy = PointBank::new();
    lazy.load_shared(Arc::from(bytes.clone()), "shared")
        .unwrap();
    let leaked: &'static [u8] = Box::leak(bytes.clone().into_boxed_slice());
    let fixed = PointBank::new();
    fixed.load_static(leaked, "static").unwrap();
    let reference = all_records(&from_file, family);
    for other in [&eager, &lazy, &fixed] {
        assert_eq!(other.stats(family).on_disk, 0);
        for (a, b) in all_records(other, family).iter().zip(&reference) {
            assert!(records_identical(a, b));
        }
    }
    // A damaged payload: the eager load refuses the buffer, the lazy load refuses the
    // record when it is read.
    let mut damaged = bytes.clone();
    let middle = footer_offset(&bytes) / 2;
    damaged[middle] ^= 0x10;
    assert!(matches!(
        PointBank::new().load_bytes(&damaged, "damaged"),
        Err(Error::Cache(_))
    ));
    let lazy_damaged = PointBank::new();
    lazy_damaged
        .load_shared(Arc::from(damaged), "damaged")
        .unwrap();
    let failures = lazy_damaged
        .infos(family)
        .iter()
        .filter(|info| matches!(lazy_damaged.record(info), Err(Error::Cache(_))))
        .count();
    assert_eq!(failures, 1);
    // Something that is not a bank.
    assert!(matches!(
        PointBank::new().load_bytes(b"not a bank at all", "text"),
        Err(Error::Cache(_))
    ));
}

fn repository(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(relative)
}

/// The shipped bank embedded in the library is `data/cache` byte for byte, and loads to
/// the same records.
#[test]
fn embedded_bank_equals_data_cache() {
    assert!(pp_hj::cache::EMBEDDED_BANK, "built without embedded-bank");
    let embedded = pp_hj::cache::embedded_files();
    assert_eq!(embedded.len(), 2);
    for (name, bytes) in embedded {
        let on_disk = std::fs::read(repository(&format!("data/cache/{name}"))).unwrap();
        assert!(
            *bytes == on_disk.as_slice(),
            "{name} differs from data/cache"
        );
        PointBank::verify_bytes(bytes, true).unwrap();
    }
    let bank = PointBank::new();
    let reports = pp_hj::cache::load_embedded(&bank).unwrap();
    assert_eq!(reports.len(), 2);
    let shipped = PointBank::new();
    for family in FAMILIES {
        shipped
            .load(repository(&format!(
                "data/cache/{}.pphj",
                family_name(family)
            )))
            .unwrap();
    }
    for family in FAMILIES {
        let (a, b) = (bank.infos(family), shipped.infos(family));
        assert_eq!(a.len(), b.len());
        assert!(a.iter().zip(&b).all(|(x, y)| x.digest == y.digest));
    }
}

/// `default_banks` with explicit paths: they come first in the reports, the embedded
/// bank follows, and at a shared point the more accurate record wins whatever the order.
/// (The environment variable is exercised in the command-line tests, in a child process.)
#[test]
fn default_banks_merge_explicit_paths_with_the_embedded_bank() {
    if std::env::var_os(pp_hj::cache::BANK_DIR_VARIABLE).is_some() {
        eprintln!("PP_HJ_CACHE_DIR is set; skipping the check of the default lookup");
        return;
    }
    let scratch = Scratch::new("defaults");
    // A more accurate copy of one shipped record, and a record at a new point.
    let shipped = PointBank::new();
    pp_hj::cache::load_embedded(&shipped).unwrap();
    let info = shipped
        .infos(Family::Planar)
        .into_iter()
        .find(|info| info.verified_digits == 24)
        .unwrap();
    let mut improved = (*shipped.record(&info).unwrap().unwrap()).clone();
    for error in improved.errors.iter_mut().flatten() {
        *error = Float::with_val(53, 0);
    }
    improved.verified_digits = 30;
    improved.provenance = "improved copy".into();
    let extra = PointBank::new();
    extra.insert_record(&improved).unwrap();
    let fresh = synthetic_record(
        Family::Planar,
        [exact(33.0), exact(-11.0), legacy_b_w()],
        5,
        15,
    );
    extra.insert_record(&fresh).unwrap();
    let directory = scratch.file("grown");
    std::fs::create_dir_all(&directory).unwrap();
    extra
        .save(Family::Planar, directory.join("grown_planar.pphj"))
        .unwrap();

    let defaults = pp_hj::cache::default_banks(&[directory.clone()]).unwrap();
    let labels: Vec<String> = defaults
        .sources
        .iter()
        .map(|report| report.path.display().to_string())
        .collect();
    assert_eq!(labels.len(), 3, "{labels:?}");
    assert!(labels[0].ends_with("grown_planar.pphj"));
    assert_eq!(labels[1], "embedded:data/cache/planar.pphj");
    assert_eq!(labels[2], "embedded:data/cache/nonplanar.pphj");
    assert_eq!(defaults.sources[1].kept, 1, "the improved record wins");
    let bank = &defaults.bank;
    assert_eq!(bank.len(Family::Planar), shipped.len(Family::Planar) + 1);
    let stored = bank
        .get(Family::Planar, &info.point, &info.root_sheets)
        .unwrap()
        .unwrap();
    assert_eq!(stored.provenance, "improved copy");
    assert!(
        bank.get(Family::Planar, &fresh.point, &fresh.root_sheets)
            .unwrap()
            .is_some()
    );
    // A missing explicit path is an error.
    assert!(pp_hj::cache::default_banks(&[scratch.file("missing.pphj")]).is_err());
}
