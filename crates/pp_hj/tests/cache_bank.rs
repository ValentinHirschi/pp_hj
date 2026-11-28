//! Tests of the point bank: on-disk format, integrity, nearest search, concurrency,
//! merging, thinning, the JSON seed bundle and the bank shipped in `data/cache`.
//!
//! The tests marked `#[ignore]` need the banks converted from the complete grid of the
//! old implementation, which are too large to ship. Create them with
//! `pp_hj_cache convert-legacy` (see `docs/cache-format.md`) and run
//!
//! ```text
//! PPHJ_LEGACY_BANKS=/directory/with/legacy_planar.pphj/and/legacy_nonplanar.pphj \
//!     cargo test --release -p pp_hj --test cache_bank -- --ignored
//! ```

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use pp_hj::Error;
use pp_hj::cache::legacy::{legacy_b_w, legacy_b_z, physical_root_sheets};
use pp_hj::cache::thin::{self, CrossingGroup, ThinOptions};
use pp_hj::cache::{
    Chamber, FAMILIES, InsertOutcome, PointBank, Query, Ranking, RecordInfo, SourceQuery,
    family_name, json, records_identical, validate_record,
};
use pp_hj::ew::{BoundaryRecord, BoundarySource, Family};
use pp_hj::symbolica::domains::float::{Complex, Float};
use pp_hj::symbolica::domains::rational::Rational;
use rayon::prelude::*;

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
            "pp_hj-cache-test-{name}-{}-{}",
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
            let (re, im) = match rng.below(6) {
                0 => (0.0, 0.0),
                1 => (scale * (rng.unit() - 0.5), 0.0),
                2 => (-0.0, scale * (rng.unit() - 0.5)),
                _ => (scale * (rng.unit() - 0.5), scale * (rng.unit() - 0.5)),
            };
            row_errors.push(if re == 0.0 && im == 0.0 {
                Float::with_val(53, 0)
            } else {
                Float::with_val(53, error)
            });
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
        provenance: format!("synthetic test record, variant {}", seed % 3),
    }
}

/// `count` physical points of both bosons, each at its four crossings, for both families.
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

fn insert_groups(bank: &PointBank, groups: &[CrossingGroup], families: &[Family], seed: u64) {
    for (index, group) in groups.iter().enumerate() {
        for (crossing, point) in group.crossings().into_iter().enumerate() {
            for &family in families {
                let record = synthetic_record(
                    family,
                    point.clone(),
                    seed + (8 * index + crossing) as u64,
                    15,
                );
                assert_eq!(bank.insert_record(&record).unwrap(), InsertOutcome::Added);
            }
        }
    }
}

fn squared_distance(a: &[Rational; 3], b: &[Rational; 3]) -> Rational {
    let mut total = Rational::zero();
    for (x, y) in a.iter().zip(b) {
        let d = x - y;
        total += &(&d * &d);
    }
    total
}

fn sheet_mask(sheets: &[bool]) -> u32 {
    sheets
        .iter()
        .enumerate()
        .fold(0, |mask, (k, &opposite)| mask | (u32::from(opposite) << k))
}

/// The exhaustive exact search that `nearest` must reproduce.
fn brute_force(
    infos: &[RecordInfo],
    family: Family,
    target: &[Rational; 3],
    limit: usize,
) -> Vec<(Rational, [Rational; 3], Vec<bool>)> {
    let chamber = Chamber::of(family, target);
    let mut candidates: Vec<(Rational, &RecordInfo)> = infos
        .iter()
        .filter(|info| info.chamber == chamber)
        .map(|info| (squared_distance(target, &info.point), info))
        .collect();
    candidates.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then(b.1.verified_digits.cmp(&a.1.verified_digits))
            .then_with(|| a.1.point.cmp(&b.1.point))
            .then_with(|| sheet_mask(&a.1.root_sheets).cmp(&sheet_mask(&b.1.root_sheets)))
    });
    candidates
        .into_iter()
        .take(limit)
        .map(|(distance, info)| (distance, info.point.clone(), info.root_sheets.clone()))
        .collect()
}

/// The exhaustive exact search that `nearest_ranked` must reproduce, for every ranking
/// and condition of a [`SourceQuery`].
fn brute_force_ranked(
    infos: &[RecordInfo],
    family: Family,
    target: &[Rational; 3],
    query: &SourceQuery,
) -> Vec<(Rational, [Rational; 3], Vec<bool>)> {
    let chamber = Chamber::of(family, target);
    let gap = |info: &RecordInfo| (&info.point[2] - &target[2]).abs();
    let mut candidates: Vec<(Rational, &RecordInfo)> = infos
        .iter()
        .filter(|info| info.chamber == chamber)
        .filter(|info| info.verified_digits >= query.min_verified_digits)
        .filter(|info| {
            query
                .max_delta_b
                .as_ref()
                .is_none_or(|max| gap(info) <= *max)
        })
        .filter(|info| {
            query
                .root_sheets
                .as_ref()
                .is_none_or(|sheets| *sheets == info.root_sheets)
        })
        .map(|info| (squared_distance(target, &info.point), info))
        .collect();
    candidates.sort_by(|a, b| {
        let first = match query.ranking {
            Ranking::Euclidean => std::cmp::Ordering::Equal,
            Ranking::MassRatioFirst => gap(a.1).cmp(&gap(b.1)),
        };
        first
            .then_with(|| a.0.cmp(&b.0))
            .then(b.1.verified_digits.cmp(&a.1.verified_digits))
            .then_with(|| a.1.point.cmp(&b.1.point))
            .then_with(|| sheet_mask(&a.1.root_sheets).cmp(&sheet_mask(&b.1.root_sheets)))
    });
    candidates
        .into_iter()
        .take(query.limit)
        .map(|(distance, info)| (distance, info.point.clone(), info.root_sheets.clone()))
        .collect()
}

/// Targets that exercise the search: random physical points at random crossings, stored
/// points themselves, and midpoints of two stored points of one chamber (exact ties).
fn search_targets(infos: &[RecordInfo], seed: u64, count: usize) -> Vec<[Rational; 3]> {
    let mut rng = Rng(seed);
    let half = Rational::from((1i64, 2i64));
    (0..count)
        .map(|index| match index % 5 {
            0 => infos[rng.below(infos.len())].point.clone(),
            1 => {
                let first = &infos[rng.below(infos.len())];
                let partner = infos
                    .iter()
                    .cycle()
                    .skip(rng.below(infos.len()))
                    .take(infos.len())
                    .find(|other| other.chamber == first.chamber && other.point != first.point);
                match partner {
                    Some(second) => [
                        &(&first.point[0] + &second.point[0]) * &half,
                        &(&first.point[1] + &second.point[1]) * &half,
                        &(&first.point[2] + &second.point[2]) * &half,
                    ],
                    None => first.point.clone(),
                }
            }
            _ => {
                let b = if rng.below(2) == 0 {
                    legacy_b_w()
                } else {
                    legacy_b_z()
                };
                let group = physical_point(&mut rng, &b);
                group.crossings()[rng.below(4)].clone()
            }
        })
        .collect()
}

/// A pool of eight worker threads: the tests must not occupy a shared host.
fn workers() -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(8)
        .build()
        .unwrap()
}

fn assert_search_matches_brute_force(bank: &PointBank, family: Family, seed: u64, count: usize) {
    let infos = bank.infos(family);
    assert!(!infos.is_empty());
    let targets = search_targets(&infos, seed, count);
    let limit = 5;
    let mismatches: Vec<String> = workers().install(|| {
        targets
            .par_iter()
            .filter_map(|target| {
                let expected = brute_force(&infos, family, target, limit);
                let found: Vec<(Rational, [Rational; 3], Vec<bool>)> = bank
                    .nearest_info(family, target, &Query::nearest(limit))
                    .into_iter()
                    .map(|(distance, info)| (distance, info.point, info.root_sheets))
                    .collect();
                (found != expected).then(|| format!("target {target:?}: {found:?} != {expected:?}"))
            })
            .collect()
    });
    assert!(
        mismatches.is_empty(),
        "{} mismatches, first: {}",
        mismatches.len(),
        mismatches[0]
    );
    // The ranking by mass ratio first equals its exhaustive search as well.
    let ranked = SourceQuery::mass_ratio_first(limit);
    let mismatches: Vec<String> = workers().install(|| {
        targets
            .par_iter()
            .filter_map(|target| {
                let expected = brute_force_ranked(&infos, family, target, &ranked);
                let found: Vec<(Rational, [Rational; 3], Vec<bool>)> = bank
                    .nearest_ranked_info(family, target, &ranked)
                    .into_iter()
                    .map(|(distance, info)| (distance, info.point, info.root_sheets))
                    .collect();
                (found != expected).then(|| format!("target {target:?}: {found:?} != {expected:?}"))
            })
            .collect()
    });
    assert!(
        mismatches.is_empty(),
        "mass ratio first: {} mismatches, first: {}",
        mismatches.len(),
        mismatches[0]
    );
    // The records returned through the trait are those of the ranking by mass ratio.
    for target in targets.iter().take(20) {
        let records = bank.nearest(family, target, limit).unwrap();
        let expected = brute_force_ranked(&infos, family, target, &ranked);
        assert_eq!(records.len(), expected.len());
        for (record, (_, point, sheets)) in records.iter().zip(&expected) {
            assert_eq!(&record.point, point);
            assert_eq!(&record.root_sheets, sheets);
            validate_record(record).unwrap();
        }
    }
}

fn synthetic_bank(seed: u64, groups: usize) -> PointBank {
    let bank = PointBank::new();
    insert_groups(
        &bank,
        &synthetic_groups(seed, groups),
        &FAMILIES,
        1000 * seed,
    );
    bank
}

/// The fingerprints written into bank files are those of the systems RustFlow builds
/// from the data embedded in this crate.
#[test]
fn fingerprints_are_those_of_the_pinned_rustflow_systems() {
    use pp_hj::rustflow::gg_hg::{HiggsJetIntegralSystem, PluginFamilyKind};
    pp_hj::data::install();
    for (family, kind) in [
        (Family::Planar, PluginFamilyKind::Planar),
        (Family::Nonplanar, PluginFamilyKind::Nonplanar),
    ] {
        assert_eq!(kind.dimension(), family.dimension());
        let system = HiggsJetIntegralSystem::load(kind, "pp_hj_cache_test").unwrap();
        assert_eq!(
            system.mathematical_fingerprint(),
            pp_hj::cache::fingerprint(family)
        );
    }
}

#[test]
fn chambers_follow_the_signs_of_the_invariants() {
    let b = legacy_b_w();
    let group = CrossingGroup {
        b: b.clone(),
        s: exact(50.0),
        t: exact(-40.0),
        u: &(&b - &exact(50.0)) - &exact(-40.0),
    };
    let [first, second, third, fourth] = group.crossings();
    for family in FAMILIES {
        let chambers = [
            Chamber::of(family, &first),
            Chamber::of(family, &second),
            Chamber::of(family, &third),
            Chamber::of(family, &fourth),
        ];
        assert_eq!(chambers[0], chambers[1]);
        assert_ne!(chambers[0], chambers[2]);
        assert_ne!(chambers[2], chambers[3]);
        assert!(chambers.iter().all(|c| c.is_physical()));
        assert_eq!(chambers[0].signs().0, [1, -1, -1, 1, 1]);
        assert_eq!(chambers[2].signs().0, [-1, -1, 1, 1, 1]);
        assert_eq!(chambers[3].signs().0, [-1, 1, -1, 1, 1]);
        assert_eq!(chambers[0].signs().1.is_some(), family == Family::Nonplanar);
    }
    // 4 - b + s changes sign at s = b - 4, which splits the non-planar chambers only.
    let near = [exact(-1.0), exact(-0.5), b.clone()];
    let far = [exact(-3.0), exact(-0.5), b.clone()];
    assert_eq!(
        Chamber::of(Family::Planar, &near),
        Chamber::of(Family::Planar, &far)
    );
    assert_ne!(
        Chamber::of(Family::Nonplanar, &near),
        Chamber::of(Family::Nonplanar, &far)
    );
    assert_eq!(Chamber::of(Family::Nonplanar, &near).signs().1, Some(1));
    assert_eq!(Chamber::of(Family::Nonplanar, &far).signs().1, Some(-1));
    let euclidean = [exact(-0.1), exact(-0.2), exact(-1.0)];
    assert!(!Chamber::of(Family::Nonplanar, &euclidean).is_physical());
    assert_eq!(
        Chamber::of(Family::Nonplanar, &near).to_string(),
        "s- t- u+ b+ (4-b)+ (4-b+s)+"
    );
}

#[test]
fn save_and_load_round_trip_is_bit_exact_and_deterministic() {
    let scratch = Scratch::new("roundtrip");
    let groups = synthetic_groups(11, 12);
    let bank = PointBank::new();
    insert_groups(&bank, &groups, &FAMILIES, 500);
    // Records with unusual content: mixed precisions, large and tiny magnitudes, signed
    // zeros, distinct errors for every coefficient.
    let mut special = synthetic_record(
        Family::Nonplanar,
        [exact(-0.1), exact(-0.2), exact(-1.0)],
        77,
        30,
    );
    for (index, value) in special.coefficients.iter_mut().flatten().enumerate() {
        let third = Rational::from((1i64 + index as i64, 3i64));
        value.re = Float::from_rational_round(
            &third,
            200 + (index % 3) as u32 * 100,
            pp_hj::symbolica::domains::backend::float::RoundingDirection::Nearest,
        );
        value.im = match index % 4 {
            0 => -Float::with_val(64, 0),
            1 => Float::with_val(64, 1.0e-300),
            2 => Float::with_val(64, -3.0e200),
            _ => Float::with_val(413, 0.1),
        };
    }
    for (index, error) in special.errors.iter_mut().flatten().enumerate() {
        *error = Float::with_val(40 + (index % 5) as u32, 1.0e-35 / (1.0 + index as f64));
    }
    special.provenance = "special record with \u{3b5} and a second line\nof text".into();
    validate_record(&special).unwrap();
    assert_eq!(bank.insert_record(&special).unwrap(), InsertOutcome::Added);

    let mut originals: Vec<BoundaryRecord> = Vec::new();
    for family in FAMILIES {
        for info in bank.infos(family) {
            originals.push((*bank.record(&info).unwrap().unwrap()).clone());
        }
    }
    // What the bank returns is what was inserted, up to the uniform precision.
    let mut normalized = special.clone();
    pp_hj::cache::normalize_precision(&mut normalized);
    let stored = bank
        .get(Family::Nonplanar, &special.point, &special.root_sheets)
        .unwrap()
        .unwrap();
    assert!(records_identical(&stored, &normalized));
    assert_eq!(pp_hj::cache::record_bits(&stored), 413);

    let mut files = Vec::new();
    for family in FAMILIES {
        let path = scratch.file(&format!("{}.pphj", family_name(family)));
        let report = bank.save(family, &path).unwrap();
        assert_eq!(report.records, bank.len(family));
        assert_eq!(report.file_bytes, std::fs::metadata(&path).unwrap().len());
        let estimate = PointBank::file_size_estimate(&bank.infos(family));
        assert!(
            report.file_bytes <= estimate && estimate - report.file_bytes < 512,
            "estimate {estimate} for a file of {} bytes",
            report.file_bytes
        );
        let verified = PointBank::verify_file(&path, true).unwrap();
        assert_eq!(verified.family, family);
        assert_eq!(verified.record_frames, bank.len(family));
        assert_eq!(verified.live_records, bank.len(family));
        files.push(path);
    }

    for eager in [false, true] {
        let loaded = PointBank::new();
        for path in &files {
            let report = if eager {
                loaded.load_eager(path)
            } else {
                loaded.load(path)
            }
            .unwrap();
            assert_eq!(report.added, report.records_in_file);
            assert_eq!(report.replaced + report.kept, 0);
        }
        assert_eq!(loaded.total_len(), originals.len());
        for original in &originals {
            let back = loaded
                .get(original.family, &original.point, &original.root_sheets)
                .unwrap()
                .expect("record present after reload");
            assert!(records_identical(&back, original));
        }
        // Saving the reloaded bank reproduces the files byte for byte.
        for (family, path) in FAMILIES.into_iter().zip(&files) {
            let again = scratch.file(&format!("again-{eager}-{}.pphj", family_name(family)));
            loaded.save(family, &again).unwrap();
            assert_eq!(std::fs::read(path).unwrap(), std::fs::read(&again).unwrap());
        }
    }

    // The file does not depend on the order in which records were inserted.
    let reversed = PointBank::new();
    for original in originals.iter().rev() {
        reversed.insert_record(original).unwrap();
    }
    for (family, path) in FAMILIES.into_iter().zip(&files) {
        let other = scratch.file(&format!("reversed-{}.pphj", family_name(family)));
        reversed.save(family, &other).unwrap();
        assert_eq!(std::fs::read(path).unwrap(), std::fs::read(&other).unwrap());
    }

    // `load_dir` finds both files.
    let directory = PointBank::new();
    let only = Scratch::new("roundtrip-dir");
    for (family, path) in FAMILIES.into_iter().zip(&files) {
        std::fs::copy(path, only.file(&format!("{}.pphj", family_name(family)))).unwrap();
    }
    std::fs::write(only.file("notes.txt"), "not a bank").unwrap();
    assert_eq!(directory.load_dir(&only.0).unwrap().len(), 2);
    assert_eq!(directory.total_len(), originals.len());
}

#[test]
fn invalid_records_are_refused() {
    let bank = PointBank::new();
    let point = [exact(30.0), exact(-10.0), legacy_b_w()];
    let good = synthetic_record(Family::Planar, point.clone(), 1, 15);
    let mut short = good.clone();
    short.coefficients[2].pop();
    assert!(matches!(
        bank.insert_record(&short),
        Err(Error::InvalidInput(_))
    ));
    let mut sheets = good.clone();
    sheets.root_sheets.push(false);
    assert!(matches!(
        bank.insert_record(&sheets),
        Err(Error::InvalidInput(_))
    ));
    let mut infinite = good.clone();
    infinite.coefficients[0][0].re = Float::with_val(64, f64::INFINITY);
    assert!(matches!(
        bank.insert_record(&infinite),
        Err(Error::InvalidInput(_))
    ));
    let mut negative = good.clone();
    negative.errors[1][1] = Float::with_val(53, -1.0e-30);
    assert!(matches!(
        bank.insert_record(&negative),
        Err(Error::InvalidInput(_))
    ));
    // An error of 1e-3 on a coefficient of modulus below 1 contradicts 15 digits ...
    let mut overclaimed = good.clone();
    overclaimed.coefficients[1][0] =
        Complex::new(Float::with_val(64, 0.5), Float::with_val(64, 0.0));
    overclaimed.errors[1][0] = Float::with_val(53, 1.0e-3);
    assert!(matches!(
        bank.insert_record(&overclaimed),
        Err(Error::Accuracy(_))
    ));
    // ... but is consistent on a coefficient of modulus 1e13.
    overclaimed.coefficients[1][0] =
        Complex::new(Float::with_val(64, 6.0e12), Float::with_val(64, -8.0e12));
    assert_eq!(
        bank.insert_record(&overclaimed).unwrap(),
        InsertOutcome::Added
    );
    assert_eq!(bank.total_len(), 1);
}

#[test]
fn the_more_accurate_record_wins_in_every_order() {
    let point = [exact(30.0), exact(-10.0), legacy_b_w()];
    let coarse = synthetic_record(Family::Planar, point.clone(), 5, 12);
    let fine = synthetic_record(Family::Planar, point.clone(), 6, 20);
    let mut finer_errors = fine.clone();
    for error in finer_errors.errors.iter_mut().flatten() {
        *error = Float::with_val(53, 1.0e-25);
    }
    let get = |bank: &PointBank| {
        bank.get(Family::Planar, &point, &fine.root_sheets)
            .unwrap()
            .unwrap()
    };

    let bank = PointBank::new();
    assert_eq!(bank.insert_record(&coarse).unwrap(), InsertOutcome::Added);
    assert_eq!(bank.insert_record(&coarse).unwrap(), InsertOutcome::Kept);
    assert_eq!(bank.insert_record(&fine).unwrap(), InsertOutcome::Replaced);
    assert_eq!(bank.insert_record(&coarse).unwrap(), InsertOutcome::Kept);
    assert!(records_identical(&get(&bank), &fine));
    // Same verified digits: the smaller largest error wins.
    assert_eq!(
        bank.insert_record(&finer_errors).unwrap(),
        InsertOutcome::Replaced
    );
    assert_eq!(bank.insert_record(&fine).unwrap(), InsertOutcome::Kept);
    assert!(records_identical(&get(&bank), &finer_errors));
    assert_eq!(bank.len(Family::Planar), 1);

    // The same point on other root sheets is a different record.
    let mut other_sheet = coarse.clone();
    other_sheet.root_sheets[0] = !other_sheet.root_sheets[0];
    assert_eq!(
        bank.insert_record(&other_sheet).unwrap(),
        InsertOutcome::Added
    );
    assert_eq!(bank.len(Family::Planar), 2);
    let on_sheet = Query {
        limit: 5,
        root_sheets: Some(other_sheet.root_sheets.clone()),
        ..Query::default()
    };
    let found = bank
        .nearest_query(Family::Planar, &point, &on_sheet)
        .unwrap();
    assert_eq!(found.len(), 1);
    assert!(records_identical(&found[0], &other_sheet));
    let accurate = Query {
        limit: 5,
        min_verified_digits: 13,
        ..Query::default()
    };
    let found = bank
        .nearest_query(Family::Planar, &point, &accurate)
        .unwrap();
    assert_eq!(found.len(), 1);
    assert!(records_identical(&found[0], &finer_errors));

    // Merging two banks gives the same result in both directions.
    let first = PointBank::new();
    first.insert_record(&coarse).unwrap();
    let second = PointBank::new();
    second.insert_record(&fine).unwrap();
    second
        .insert_record(&synthetic_record(Family::Nonplanar, point.clone(), 9, 15))
        .unwrap();
    let forward = PointBank::new();
    forward.extend(&first).unwrap();
    let report = forward.extend(&second).unwrap();
    assert_eq!((report.added, report.replaced, report.kept), (1, 1, 0));
    let backward = PointBank::new();
    backward.extend(&second).unwrap();
    let report = backward.extend(&first).unwrap();
    assert_eq!((report.added, report.replaced, report.kept), (0, 0, 1));
    for merged in [&forward, &backward] {
        assert!(records_identical(&get(merged), &fine));
        assert_eq!(merged.len(Family::Nonplanar), 1);
    }
}

#[test]
fn append_extends_a_file_without_rewriting_it() {
    let scratch = Scratch::new("append");
    let path = scratch.file("user.pphj");
    let groups = synthetic_groups(21, 6);
    let bank = PointBank::new();
    insert_groups(&bank, &groups[..3], &[Family::Planar], 900);
    let first = bank.append(Family::Planar, &path).unwrap();
    assert_eq!((first.appended, first.records_in_file), (12, 12));
    let original = std::fs::read(&path).unwrap();

    // Nothing new: the sealed file is left untouched.
    let idle = bank.append(Family::Planar, &path).unwrap();
    assert_eq!(idle.appended, 0);
    assert_eq!(std::fs::read(&path).unwrap(), original);

    // New points and a more accurate record at an existing point.
    insert_groups(&bank, &groups[3..], &[Family::Planar], 950);
    let improved_point = groups[0].crossings()[1].clone();
    let improved = synthetic_record(Family::Planar, improved_point.clone(), 4242, 18);
    assert_eq!(
        bank.insert_record(&improved).unwrap(),
        InsertOutcome::Replaced
    );
    let second = bank.append(Family::Planar, &path).unwrap();
    assert_eq!((second.appended, second.records_in_file), (13, 25));
    let grown = std::fs::read(&path).unwrap();
    // Existing frames are kept byte for byte: everything before the old footer.
    let frames = u64::from_le_bytes(
        original[original.len() - 48..original.len() - 40]
            .try_into()
            .unwrap(),
    ) as usize;
    assert_eq!(grown[..frames], original[..frames]);

    let verified = PointBank::verify_file(&path, true).unwrap();
    assert_eq!((verified.record_frames, verified.live_records), (25, 24));
    let loaded = PointBank::new();
    let report = loaded.load(&path).unwrap();
    assert_eq!(report.records_in_file, 25);
    assert_eq!(report.added, 24);
    assert_eq!(report.replaced + report.kept, 1);
    assert_eq!(loaded.len(Family::Planar), 24);
    let back = loaded
        .get(Family::Planar, &improved_point, &improved.root_sheets)
        .unwrap()
        .unwrap();
    assert!(records_identical(&back, &improved));

    // Rewriting compacts the file: the superseded frame is gone.
    let compact = scratch.file("compact.pphj");
    assert_eq!(loaded.save(Family::Planar, &compact).unwrap().records, 24);
    let direct = scratch.file("direct.pphj");
    bank.save(Family::Planar, &direct).unwrap();
    assert_eq!(
        std::fs::read(&compact).unwrap(),
        std::fs::read(&direct).unwrap()
    );

    // A file of the other family cannot be extended with planar records.
    let other = scratch.file("nonplanar.pphj");
    synthetic_bank(3, 1)
        .save(Family::Nonplanar, &other)
        .unwrap();
    assert!(matches!(
        bank.append(Family::Planar, &other),
        Err(Error::Cache(_))
    ));
}

/// Load a file lazily and fetch every record. `Ok` carries the records by point.
fn load_everything(path: &Path, family: Family) -> pp_hj::Result<Vec<Arc<BoundaryRecord>>> {
    let bank = PointBank::new();
    bank.load(path)?;
    let mut records = Vec::new();
    for info in bank.infos(family) {
        records.push(bank.record(&info)?.expect("listed record"));
    }
    Ok(records)
}

#[test]
fn corrupted_and_wrong_family_files_are_rejected() {
    let scratch = Scratch::new("corrupt");
    let family = Family::Planar;
    let bank = PointBank::new();
    insert_groups(&bank, &synthetic_groups(31, 2), &[family], 300);
    let path = scratch.file("good.pphj");
    bank.save(family, &path).unwrap();
    let good = std::fs::read(&path).unwrap();
    let originals = load_everything(&path, family).unwrap();
    assert_eq!(originals.len(), 8);

    // A wrong family is refused when one is requested.
    assert!(matches!(
        PointBank::new().load_family(&path, Family::Nonplanar),
        Err(Error::Cache(_))
    ));
    assert_eq!(
        PointBank::new().load_family(&path, family).unwrap().added,
        8
    );

    // Flip one bit at a time across the whole file: the full check always notices, and a
    // lazy load either fails with a cache error or returns exactly the original records
    // (damage confined to the redundant copy of a provenance text).
    let damaged = scratch.file("damaged.pphj");
    let mut positions: Vec<usize> = (0..good.len()).step_by(41).collect();
    positions.extend([
        8,
        12,
        13,
        96,
        127,
        128,
        129,
        133,
        good.len() - 48,
        good.len() - 40,
        good.len() - 1,
    ]);
    let mut silent = 0;
    for &position in &positions {
        let mut bytes = good.clone();
        bytes[position] ^= 1 << (position % 8);
        std::fs::write(&damaged, &bytes).unwrap();
        assert!(
            matches!(PointBank::verify_file(&damaged, true), Err(Error::Cache(_))),
            "bit flip at byte {position} not detected"
        );
        match load_everything(&damaged, family) {
            Err(Error::Cache(_)) => {}
            Err(other) => panic!("bit flip at byte {position}: unexpected error {other}"),
            Ok(records) => {
                silent += 1;
                assert_eq!(records.len(), originals.len());
                for (record, original) in records.iter().zip(&originals) {
                    assert!(
                        records_identical(record, original),
                        "wrong data after a bit flip at byte {position}"
                    );
                }
            }
        }
    }
    assert!(
        silent < positions.len() / 10,
        "{silent} of {} flips went unnoticed by a lazy load",
        positions.len()
    );

    // A header that names the other family: first with the stale header checksum, then
    // with a consistent one, where the fingerprint no longer fits the declared family.
    let mut wrong_family = good.clone();
    wrong_family[12] = 2;
    std::fs::write(&damaged, &wrong_family).unwrap();
    assert!(matches!(
        PointBank::new().load(&damaged),
        Err(Error::Cache(_))
    ));
    wrong_family[13] = 8;
    wrong_family[14..16].copy_from_slice(&61u16.to_le_bytes());
    let digest = blake3::hash(&wrong_family[..96]);
    wrong_family[96..128].copy_from_slice(digest.as_bytes());
    std::fs::write(&damaged, &wrong_family).unwrap();
    match PointBank::new().load(&damaged) {
        Err(Error::Cache(message)) => assert!(message.contains("fingerprint"), "{message}"),
        other => panic!(
            "wrong-family header accepted: {:?}",
            other.map(|report| report.family)
        ),
    }

    // Files without a complete header and files that are not banks are refused. An
    // empty file is the exception: it loads as a bank without records (as append treats
    // it), but a verification still refuses it.
    for length in [0, 5, 127] {
        std::fs::write(&damaged, &good[..length]).unwrap();
        if length == 0 {
            let report = PointBank::new().load(&damaged).unwrap();
            assert!(report.empty && report.records_in_file == 0);
        } else {
            assert!(
                matches!(PointBank::new().load(&damaged), Err(Error::Cache(_))),
                "truncation to {length} bytes accepted"
            );
        }
        assert!(matches!(
            PointBank::verify_file(&damaged, false),
            Err(Error::Cache(_))
        ));
    }
    std::fs::write(&damaged, b"{{vv[1] -> 1/2}, {{0}}, 0}\n".repeat(40)).unwrap();
    assert!(matches!(
        PointBank::new().load(&damaged),
        Err(Error::Cache(_))
    ));
    // A truncated file (as left by an interrupted append) loads by scanning: exactly
    // its complete records, identical to the originals, and the damage is reported. A
    // full verification still refuses it.
    for length in [128, 500, good.len() / 2, good.len() - 49, good.len() - 1] {
        std::fs::write(&damaged, &good[..length]).unwrap();
        assert!(matches!(
            PointBank::verify_file(&damaged, false),
            Err(Error::Cache(_))
        ));
        let partial = PointBank::new();
        let report = partial.load(&damaged).unwrap();
        assert!(report.damage.is_some(), "truncation to {length} bytes");
        assert!(report.added <= originals.len());
        for info in partial.infos(family) {
            let record = partial.record(&info).unwrap().unwrap();
            let original = bank.record(&info).unwrap().unwrap();
            assert!(records_identical(&record, &original));
        }
        if length >= good.len() - 49 {
            assert_eq!(report.added, originals.len());
        }
    }
    let mut appended = good.clone();
    appended.extend_from_slice(b"trailing garbage");
    std::fs::write(&damaged, &appended).unwrap();
    assert!(matches!(
        PointBank::verify_file(&damaged, true),
        Err(Error::Cache(_))
    ));
    let report = PointBank::new().load(&damaged).unwrap();
    assert_eq!(report.added, originals.len());
    assert!(report.damage.is_some());

    // Recovery reads the complete frames of a file that lost its footer.
    let footer_offset =
        u64::from_le_bytes(good[good.len() - 48..good.len() - 40].try_into().unwrap()) as usize;
    std::fs::write(&damaged, &good[..footer_offset]).unwrap();
    let recovered = PointBank::new();
    let report = recovered.recover(&damaged).unwrap();
    assert_eq!((report.added, report.damage.clone()), (8, None));
    std::fs::write(&damaged, &good[..footer_offset - 100]).unwrap();
    let partial = PointBank::new();
    let report = partial.recover(&damaged).unwrap();
    assert_eq!(report.added, 7);
    assert!(report.damage.is_some());
    for info in partial.infos(family) {
        let record = partial.record(&info).unwrap().unwrap();
        let original = bank.record(&info).unwrap().unwrap();
        assert!(records_identical(&record, &original));
    }
    // A sealed file is recovered completely as well.
    let whole = PointBank::new();
    assert_eq!(whole.recover(&path).unwrap().added, 8);
}

#[test]
fn nearest_equals_exhaustive_exact_search() {
    // 800 physical points at four crossings: 3,200 records per family.
    let bank = synthetic_bank(5, 800);
    for (family, seed) in [(Family::Planar, 101), (Family::Nonplanar, 202)] {
        assert_eq!(bank.len(family), 3200);
        assert_search_matches_brute_force(&bank, family, seed, 1000);
    }
    // Both sides of 4 - b + s are populated in the non-planar family and never mixed.
    let stats = bank.stats(Family::Nonplanar);
    assert_eq!(stats.by_chamber().len(), 5);
    assert_eq!(bank.stats(Family::Planar).by_chamber().len(), 3);
    // Restricting to the boson of the target never returns the other boson's records.
    for target in search_targets(&bank.infos(Family::Planar), 909, 50) {
        let same_boson = Query {
            limit: 6,
            same_b: true,
            ..Query::default()
        };
        let found = bank.nearest_info(Family::Planar, &target, &same_boson);
        assert!(found.iter().all(|(_, info)| info.point[2] == target[2]));
        let any = bank.nearest_info(Family::Planar, &target, &Query::nearest(6));
        if target[2] == legacy_b_w() || target[2] == legacy_b_z() {
            assert_eq!(found.len(), 6);
            assert!(found[0].0 >= any[0].0);
        } else {
            assert!(found.is_empty() && any.len() == 6);
        }
    }
    // An empty chamber and a zero limit give no records.
    let euclidean = [exact(-0.1), exact(-0.2), exact(-1.0)];
    assert!(
        bank.nearest(Family::Planar, &euclidean, 3)
            .unwrap()
            .is_empty()
    );
    let target = bank.infos(Family::Planar)[0].point.clone();
    assert!(bank.nearest(Family::Planar, &target, 0).unwrap().is_empty());
    // A limit beyond the size of the chamber returns the whole chamber, sorted.
    let everything = bank.nearest_info(Family::Planar, &target, &Query::nearest(100_000));
    let chamber = Chamber::of(Family::Planar, &target);
    assert_eq!(
        everything.len(),
        bank.stats(Family::Planar).by_chamber()[&chamber]
    );
    assert!(everything.windows(2).all(|pair| pair[0].0 <= pair[1].0));
    assert!(everything[0].0.is_zero());
}

#[test]
fn nearest_search_survives_a_save_and_lazy_load() {
    let scratch = Scratch::new("search");
    let bank = synthetic_bank(8, 150);
    let loaded = PointBank::new();
    for family in FAMILIES {
        let path = scratch.file(&format!("{}.pphj", family_name(family)));
        bank.save(family, &path).unwrap();
        loaded.load(&path).unwrap();
    }
    for (family, seed) in [(Family::Planar, 303), (Family::Nonplanar, 404)] {
        assert_eq!(loaded.stats(family).on_disk, 600);
        assert_search_matches_brute_force(&loaded, family, seed, 200);
    }
}

#[test]
fn concurrent_inserts_and_queries() {
    let groups = synthetic_groups(41, 400);
    let (initial, later) = groups.split_at(100);
    let bank = PointBank::new();
    insert_groups(&bank, initial, &FAMILIES, 7000);
    // Work items: new records, more accurate versions of existing records, and queries.
    let mut new_records = Vec::new();
    for (index, group) in later.iter().enumerate() {
        for (crossing, point) in group.crossings().into_iter().enumerate() {
            for family in FAMILIES {
                new_records.push(synthetic_record(
                    family,
                    point.clone(),
                    9000 + (8 * index + crossing) as u64,
                    15,
                ));
            }
        }
    }
    let mut improved = Vec::new();
    for (index, group) in initial.iter().enumerate() {
        let point = group.crossings()[index % 4].clone();
        improved.push(synthetic_record(
            FAMILIES[index % 2],
            point,
            20_000 + index as u64,
            18,
        ));
    }
    let targets: Vec<(Family, [Rational; 3])> = {
        let mut rng = Rng(99);
        (0..3000)
            .map(|index| {
                let b = if index % 2 == 0 {
                    legacy_b_w()
                } else {
                    legacy_b_z()
                };
                let group = physical_point(&mut rng, &b);
                (FAMILIES[index % 2], group.crossings()[rng.below(4)].clone())
            })
            .collect()
    };
    workers().install(|| {
        rayon::scope(|scope| {
            scope.spawn(|_| {
                new_records.par_iter().for_each(|record| {
                    assert_eq!(bank.insert_record(record).unwrap(), InsertOutcome::Added);
                });
            });
            scope.spawn(|_| {
                improved.par_iter().for_each(|record| {
                    assert_eq!(bank.insert_record(record).unwrap(), InsertOutcome::Replaced);
                });
            });
            scope.spawn(|_| {
                targets.par_iter().for_each(|(family, target)| {
                    let chamber = Chamber::of(*family, target);
                    let found = bank.nearest(*family, target, 4).unwrap();
                    assert_eq!(found.len(), 4, "every chamber holds at least 100 records");
                    let mut previous = Rational::zero();
                    for record in &found {
                        assert_eq!(record.family, *family);
                        assert_eq!(Chamber::of(*family, &record.point), chamber);
                        let distance = squared_distance(target, &record.point);
                        assert!(distance >= previous);
                        previous = distance;
                        assert!(record.verified_digits == 15 || record.verified_digits == 18);
                    }
                });
            });
        });
    });
    for family in FAMILIES {
        assert_eq!(bank.len(family), 1600);
    }
    for record in new_records.iter().chain(&improved) {
        let stored = bank
            .get(record.family, &record.point, &record.root_sheets)
            .unwrap()
            .unwrap();
        assert!(records_identical(&stored, record));
    }
    // After the concurrent phase the index is consistent.
    assert_search_matches_brute_force(&bank, Family::Planar, 505, 300);
    assert_search_matches_brute_force(&bank, Family::Nonplanar, 606, 300);
}

#[test]
fn thinning_keeps_complete_crossing_groups_and_every_cell() {
    let groups = synthetic_groups(51, 300);
    let bank = PointBank::new();
    insert_groups(&bank, &groups, &FAMILIES, 4000);
    // An incomplete group (one non-planar crossing missing) and a Euclidean point.
    let mut rng = Rng(1234);
    let incomplete = physical_point(&mut rng, &legacy_b_w());
    for (crossing, point) in incomplete.crossings().into_iter().enumerate() {
        bank.insert_record(&synthetic_record(Family::Planar, point.clone(), 1, 15))
            .unwrap();
        if crossing != 3 {
            bank.insert_record(&synthetic_record(Family::Nonplanar, point, 2, 15))
                .unwrap();
        }
    }
    let euclidean = [exact(-0.1), exact(-0.2), exact(-1.0)];
    for family in FAMILIES {
        bank.insert_record(&synthetic_record(family, euclidean.clone(), 3, 15))
            .unwrap();
    }

    let arranged = thin::grouping(&bank);
    assert_eq!(arranged.complete.len(), 300);
    assert_eq!(arranged.incomplete, vec![incomplete.clone()]);
    assert_eq!(arranged.unphysical_records, [1, 1]);
    assert_eq!(arranged.orphan_records, [4, 3]);

    let plan = |max_groups: usize, forced: Vec<[Rational; 3]>| {
        thin::plan(
            &bank,
            &ThinOptions {
                max_groups: Some(max_groups),
                forced_points: forced,
                allow_uncovered: max_groups < 8,
                ..ThinOptions::default()
            },
        )
        .unwrap()
    };
    let small = plan(20, Vec::new());
    let large = plan(60, Vec::new());
    assert_eq!(small.selected.len(), 20);
    assert_eq!(large.selected.len(), 60);
    assert_eq!(large.selected[..20], small.selected[..]);
    assert_eq!(large.complete_groups, 300);
    assert_eq!(large.incomplete_groups, 1);
    // Both bosons, each with all four sign combinations of (4-b+u, 4-b+t).
    assert_eq!(large.cells, 8);
    let cells: std::collections::HashSet<_> = large.selected[..8]
        .iter()
        .map(CrossingGroup::cell)
        .collect();
    assert_eq!(
        cells.len(),
        8,
        "every cell is seeded before any cell gets a second group"
    );
    assert!(large.covering_radius[..7].iter().all(|r| r.is_infinite()));
    assert!(
        large.covering_radius[7..]
            .windows(2)
            .all(|pair| pair[1] <= pair[0])
    );
    assert!(!large.selected.contains(&incomplete));

    let thinned = thin::apply(&bank, &large).unwrap();
    for family in FAMILIES {
        assert_eq!(thinned.len(family), 4 * 60 + 1);
        assert_eq!(
            bank.stats(family).by_chamber().len(),
            thinned.stats(family).by_chamber().len()
        );
    }
    let rearranged = thin::grouping(&thinned);
    assert_eq!(rearranged.complete.len(), 60);
    assert_eq!(rearranged.orphan_records, [0, 0]);
    let coverage = workers().install(|| thin::coverage(&bank, &thinned));
    assert_eq!(
        (
            coverage.groups,
            coverage.retained_groups,
            coverage.uncovered_groups
        ),
        (300, 60, 0)
    );
    let radius = *large.covering_radius.last().unwrap();
    assert!((coverage.log_distance.max - radius).abs() <= 1.0e-12 * radius);
    assert!(coverage.log_distance.median <= radius);
    assert!(coverage.chambers.iter().all(|chamber| chamber.retained > 0));

    // Forced points come first, whatever the limit.
    let wanted = groups[17].clone();
    let forced = plan(1, vec![wanted.crossings()[2].clone()]);
    assert_eq!(forced.selected, vec![wanted]);
    assert_eq!(forced.forced_groups, 1);

    // A size budget is respected by the files that are written.
    let scratch = Scratch::new("thin");
    let budget = 600_000;
    let by_size = thin::plan(
        &bank,
        &ThinOptions {
            max_bytes: Some(budget),
            ..ThinOptions::default()
        },
    )
    .unwrap();
    assert!(by_size.selected.len() > 8 && by_size.selected.len() < 300);
    let subset = thin::apply(&bank, &by_size).unwrap();
    let mut total = 0;
    for family in FAMILIES {
        total += subset
            .save(
                family,
                scratch.file(&format!("{}.pphj", family_name(family))),
            )
            .unwrap()
            .file_bytes;
    }
    assert!(
        total <= budget,
        "{total} bytes written for a budget of {budget}"
    );
    assert!(by_size.estimated_bytes >= total && by_size.estimated_bytes - total < 4096);
    assert!(
        total > budget * 9 / 10,
        "the budget is used: {total} of {budget}"
    );

    // A radius limit stops the selection once every group is that close to a kept one.
    let by_radius = thin::plan(
        &bank,
        &ThinOptions {
            radius: Some(1.5),
            ..ThinOptions::default()
        },
    )
    .unwrap();
    assert!(*by_radius.covering_radius.last().unwrap() <= 1.5);
    assert!(by_radius.covering_radius[by_radius.selected.len() - 2] > 1.5);
}

fn repository(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(relative)
}

#[test]
fn seed_bundle_round_trips_through_a_bank() {
    let scratch = Scratch::new("json");
    let bundle = repository("data/seeds/boundaries.json.gz");
    json::check_manifest(repository("data/seeds/boundaries-manifest.json"), &bundle).unwrap();
    let records = json::read_bundle_file(&bundle).unwrap();
    assert_eq!(records.len(), 16);
    let bank = PointBank::new();
    for record in &records {
        assert_eq!(record.verified_digits, 40);
        assert_eq!(pp_hj::cache::record_bits(record), 415);
        assert_eq!(
            record.root_sheets,
            physical_root_sheets(record.family, &record.point)
        );
        assert_eq!(bank.insert_record(record).unwrap(), InsertOutcome::Added);
    }
    let reloaded = PointBank::new();
    for family in FAMILIES {
        assert_eq!(bank.len(family), 8);
        let path = scratch.file(&format!("seeds_{}.pphj", family_name(family)));
        bank.save(family, &path).unwrap();
        PointBank::verify_file(&path, true).unwrap();
        reloaded.load(&path).unwrap();
    }
    for record in &records {
        let back = reloaded
            .get(record.family, &record.point, &record.root_sheets)
            .unwrap()
            .unwrap();
        assert!(records_identical(&back, record));
    }

    // Export in the order of the original bundle and compare the JSON documents.
    let exported = scratch.file("exported.json.gz");
    let manifest = scratch.file("exported-manifest.json");
    let summary = json::write_bundle_file(
        &exported,
        records
            .iter()
            .map(|record| -> pp_hj::Result<Arc<BoundaryRecord>> {
                Ok(reloaded
                    .get(record.family, &record.point, &record.root_sheets)?
                    .expect("stored"))
            }),
        "round-trip test",
        Some(&manifest),
    )
    .unwrap();
    assert_eq!((summary.records, summary.complex_coefficients), (16, 4360));
    assert_eq!((summary.verified_digits, summary.working_bits), (40, 415));
    json::check_manifest(&manifest, &exported).unwrap();
    let parse = |path: &Path| -> serde_json::Value {
        let mut text = String::new();
        std::io::Read::read_to_string(
            &mut flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap()),
            &mut text,
        )
        .unwrap();
        serde_json::from_str(&text).unwrap()
    };
    let (original, written) = (parse(&bundle), parse(&exported));
    assert_eq!(original["boundaries"], written["boundaries"]);
    assert_eq!(original["schema"], written["schema"]);
    assert_eq!(original["encoding"], written["encoding"]);
    let again = json::read_bundle_file(&exported).unwrap();
    assert!(
        again
            .iter()
            .zip(&records)
            .all(|(a, b)| records_identical(a, b))
    );

    // A manifest for another file or another system is refused.
    assert!(matches!(
        json::check_manifest(repository("data/seeds/boundaries-manifest.json"), &exported),
        Err(Error::Cache(_))
    ));
    // Records that never were in a bundle are exported with generated metadata.
    let plain = scratch.file("plain.json");
    let synthetic = synthetic_record(
        Family::Planar,
        [exact(30.0), exact(-10.0), legacy_b_z()],
        1,
        15,
    );
    json::write_bundle_file(&plain, [Ok(Arc::new(synthetic.clone()))], "synthetic", None).unwrap();
    let back = json::read_bundle_file(&plain).unwrap();
    assert_eq!(back.len(), 1);
    assert_eq!(back[0].point, synthetic.point);
    assert_eq!(back[0].coefficients.len(), 5);
    assert!(back[0].provenance.starts_with(&synthetic.provenance));
    assert!(back[0].provenance.contains("label=Z-Planar_EW1-p0"));
}

#[test]
fn rounding_to_the_error_shrinks_records_without_breaking_their_claims() {
    let seeds = json::read_bundle_file(repository("data/seeds/boundaries.json.gz")).unwrap();
    let full = PointBank::new();
    let compact = PointBank::new();
    for seed in &seeds {
        let mut rounded = seed.clone();
        let grid_bits = pp_hj::cache::round_to_error(&mut rounded, 24)
            .unwrap()
            .unwrap();
        pp_hj::cache::compact_errors(&mut rounded, 16).unwrap();
        validate_record(&rounded).unwrap();
        // Errors of 1e-70 to 2e-57 put the grid between 2^-212 and 2^-256.
        assert!((200..=260).contains(&grid_bits), "grid 2^-{grid_bits}");
        assert_eq!(rounded.verified_digits, seed.verified_digits);
        assert!(pp_hj::cache::record_bits(&rounded) <= 320);
        for ((new, old), error) in rounded
            .coefficients
            .iter()
            .flatten()
            .zip(seed.coefficients.iter().flatten())
            .zip(rounded.errors.iter().flatten())
        {
            let re = &new.re.to_rational() - &old.re.to_rational();
            let im = &new.im.to_rational() - &old.im.to_rational();
            let moved = &(&re * &re) + &(&im * &im);
            let error = error.to_rational();
            assert!(moved <= &error * &error);
            // Values are multiples of the grid step.
            let scaled = &new.re.to_rational()
                * &Rational::from(
                    pp_hj::symbolica::domains::integer::Integer::one() << grid_bits as u64,
                );
            assert!(scaled.is_integer());
        }
        full.insert_record(seed).unwrap();
        compact.insert_record(&rounded).unwrap();
    }
    for family in FAMILIES {
        let (before, after) = (
            full.stats(family).stored_bytes,
            compact.stats(family).stored_bytes,
        );
        assert!(2 * after < before, "{family:?}: {before} -> {after} bytes");
    }
    // A record without error estimates is left alone.
    let mut exact = synthetic_record(
        Family::Planar,
        [exact(30.0), exact(-10.0), legacy_b_w()],
        3,
        15,
    );
    for error in exact.errors.iter_mut().flatten() {
        *error = Float::with_val(53, 0);
    }
    let untouched = exact.clone();
    assert_eq!(pp_hj::cache::round_to_error(&mut exact, 24).unwrap(), None);
    assert!(records_identical(&exact, &untouched));
}

/// The bank shipped in `data/cache`: both files are intact, hold the sixteen native seeds
/// unchanged, and contain only complete crossing groups besides the Euclidean base points.
#[test]
fn shipped_bank_is_intact_and_usable() {
    let directory = repository("data/cache");
    if std::env::var_os(pp_hj::cache::BANK_DIR_VARIABLE).is_none() {
        // Without an override the default directory is the shipped one.
        let default = PointBank::new();
        let loaded = default.load_dir(pp_hj::cache::default_bank_dir()).unwrap();
        assert_eq!(loaded.len(), 2);
        assert_eq!(
            default.total_len(),
            loaded.iter().map(|report| report.added).sum::<usize>()
        );
    }
    let bank = PointBank::new();
    let mut total_bytes = 0;
    for family in FAMILIES {
        let path = directory.join(format!("{}.pphj", family_name(family)));
        let verified = PointBank::verify_file(&path, true).unwrap();
        assert_eq!(verified.family, family);
        assert_eq!(verified.record_frames, verified.live_records);
        total_bytes += verified.file_bytes;
        assert_eq!(
            bank.load_family(&path, family).unwrap().added,
            verified.live_records
        );
    }
    assert!(
        total_bytes <= 15_000_000,
        "shipped bank has {total_bytes} bytes"
    );
    for record in json::read_bundle_file(repository("data/seeds/boundaries.json.gz")).unwrap() {
        let stored = bank
            .get(record.family, &record.point, &record.root_sheets)
            .unwrap()
            .unwrap();
        assert!(
            records_identical(&stored, &record),
            "seed differs in the shipped bank"
        );
    }
    let arranged = thin::grouping(&bank);
    assert!(arranged.complete.len() >= 200);
    assert!(arranged.incomplete.is_empty());
    assert_eq!(arranged.orphan_records, [0, 0]);
    assert_eq!(arranged.unphysical_records, [1, 1]);
    // Both bosons populate the three physical chambers of the planar family and all five
    // of the non-planar family.
    for (family, chambers) in [(Family::Planar, 3), (Family::Nonplanar, 5)] {
        for b in [legacy_b_w(), legacy_b_z()] {
            let populated = bank
                .stats(family)
                .by_b_and_chamber
                .keys()
                .filter(|(value, chamber)| *value == b && chamber.is_physical())
                .count();
            assert_eq!(populated, chambers, "{family:?} chambers for b = {b:?}");
        }
        assert_eq!(bank.len(family), 4 * arranged.complete.len() + 1);
    }
    // The default mass ratios of the grid make the shipped bank apply directly.
    let target = [exact(40.0), exact(-12.5), legacy_b_w()];
    for family in FAMILIES {
        let nearest = bank.nearest(family, &target, 2).unwrap();
        assert_eq!(nearest.len(), 2);
        assert!(nearest.iter().all(|record| record.verified_digits >= 24));
    }
}

fn legacy_banks() -> PointBank {
    let directory = std::env::var_os("PPHJ_LEGACY_BANKS")
        .map(PathBuf::from)
        .expect("set PPHJ_LEGACY_BANKS to the directory holding legacy_planar.pphj and legacy_nonplanar.pphj");
    let bank = PointBank::new();
    for family in FAMILIES {
        bank.load_family(
            directory.join(format!("legacy_{}.pphj", family_name(family))),
            family,
        )
        .unwrap();
    }
    bank
}

#[test]
#[ignore = "needs the converted legacy banks; set PPHJ_LEGACY_BANKS"]
fn nearest_equals_exhaustive_exact_search_on_the_legacy_banks() {
    let bank = legacy_banks();
    for (family, seed) in [(Family::Planar, 707), (Family::Nonplanar, 808)] {
        assert!(bank.len(family) > 32_000);
        assert_search_matches_brute_force(&bank, family, seed, 1000);
    }
}

#[test]
#[ignore = "needs the converted legacy banks; set PPHJ_LEGACY_BANKS"]
fn shipped_bank_covers_every_chamber_of_the_legacy_grid() {
    let full = legacy_banks();
    let shipped = PointBank::new();
    shipped.load_dir(repository("data/cache")).unwrap();
    let coverage = workers().install(|| thin::coverage(&full, &shipped));
    assert_eq!(coverage.uncovered_groups, 0);
    assert_eq!(coverage.groups, thin::grouping(&full).complete.len());
    for chamber in &coverage.chambers {
        if chamber.chamber.is_physical() {
            assert!(chamber.retained > 0, "{chamber:?}");
            assert_eq!(chamber.distance.count, chamber.records);
        }
    }
    // Every legacy group is within this distance in (ln|t|, ln|u|) of a shipped group of
    // its cell; the value is the covering radius reported in data/cache/MANIFEST.json.
    let manifest: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(repository("data/cache/MANIFEST.json")).unwrap(),
    )
    .unwrap();
    let documented = manifest["covering_radius"].as_f64().unwrap();
    assert!(
        (coverage.log_distance.max - documented).abs() < 1.0e-9,
        "{} vs {documented}",
        coverage.log_distance.max
    );
    assert!(documented < 3.0);
    // Shipped records that came from the legacy grid are identical to the full bank's.
    for family in FAMILIES {
        for info in shipped.infos(family) {
            if info.verified_digits == 24 {
                let full_record = full
                    .record(&info)
                    .unwrap()
                    .expect("shipped legacy record is in the full bank");
                let shipped_record = shipped.record(&info).unwrap().unwrap();
                assert!(records_identical(&full_record, &shipped_record));
            }
        }
    }
}
