//! Tests of the ranking of transport sources by mass ratio: records with the target's
//! `b` come first, then the nearest `b`, so that a W query never gets a Z record first
//! when a W record exists in the chamber. On a synthetic bank, the shipped bank and (with
//! `PPHJ_LEGACY_BANKS`, ignored by default) the full converted grid of the old
//! implementation:
//!
//! ```text
//! PPHJ_LEGACY_BANKS=/directory/with/legacy_planar.pphj/and/legacy_nonplanar.pphj \
//!     cargo test --release -p pp_hj --test cache_ranking -- --ignored
//! ```
//!
//! The equality of the ranked search with an exhaustive exact search is tested in
//! `cache_bank.rs` (`assert_search_matches_brute_force`, both rankings).

use std::collections::BTreeSet;
use std::path::PathBuf;

use pp_hj::cache::legacy::{legacy_b_w, legacy_b_z, physical_root_sheets};
use pp_hj::cache::thin::CrossingGroup;
use pp_hj::cache::{Chamber, FAMILIES, PointBank, Ranking, SourceQuery, family_name};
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

fn exact(value: f64) -> Rational {
    Rational::try_from(value).expect("finite double")
}

/// A physical point with `s - b = 10^x`, `x` uniform in `[low, high]`, and a random
/// scattering angle.
fn physical_point(rng: &mut Rng, b: &Rational, low: f64, high: f64) -> CrossingGroup {
    let excess = 10f64.powf(low + (high - low) * rng.unit());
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
        provenance: "ranking test record".into(),
    }
}

/// Outcome of [`check_ranking`].
#[derive(Default, Debug)]
struct Tally {
    /// Targets whose chamber holds a record with the target's `b`.
    with_own_b: usize,
    /// Targets whose chamber holds records, but none with the target's `b`.
    without_own_b: usize,
    /// Targets in a chamber without records.
    empty: usize,
    /// Targets for which the Euclidean ranking puts another `b` first although the
    /// chamber has records with the target's `b` (the behaviour the ranking fixes).
    euclidean_other_first: usize,
}

/// For `count` random targets per family and boson (W and Z ratio), check that the
/// ranking by mass ratio puts the records with the target's `b` first whenever the
/// chamber has any, that the `b` values come in order of their distance to the target's,
/// and that the trait method of the bank agrees.
fn check_ranking(bank: &PointBank, seed: u64, count: usize, low: f64, high: f64) -> Tally {
    let mut rng = Rng(seed);
    let mut tally = Tally::default();
    for family in FAMILIES {
        let populated: BTreeSet<(Rational, Chamber)> =
            bank.stats(family).by_b_and_chamber.into_keys().collect();
        for b in [legacy_b_w(), legacy_b_z()] {
            for _ in 0..count {
                let group = physical_point(&mut rng, &b, low, high);
                let target = group.crossings()[rng.below(4)].clone();
                let chamber = Chamber::of(family, &target);
                let has_own = populated.contains(&(b.clone(), chamber));
                let ranked =
                    bank.nearest_ranked_info(family, &target, &SourceQuery::mass_ratio_first(6));
                if ranked.is_empty() {
                    assert!(!populated.iter().any(|(_, c)| *c == chamber));
                    tally.empty += 1;
                    continue;
                }
                let gaps: Vec<Rational> = ranked
                    .iter()
                    .map(|(_, info)| (&info.point[2] - &b).abs())
                    .collect();
                assert!(
                    gaps.windows(2).all(|pair| pair[0] <= pair[1]),
                    "{family:?} {target:?}: b values out of order"
                );
                if has_own {
                    tally.with_own_b += 1;
                    assert_eq!(
                        ranked[0].1.point[2], b,
                        "{family:?} {target:?}: a record of another b comes first"
                    );
                    let first = bank.nearest(family, &target, 1).unwrap();
                    assert_eq!(first[0].point[2], b);
                    assert_eq!(first[0].point, ranked[0].1.point);
                    let euclidean =
                        bank.nearest_ranked_info(family, &target, &SourceQuery::euclidean(1));
                    if euclidean[0].1.point[2] != b {
                        tally.euclidean_other_first += 1;
                    }
                } else {
                    tally.without_own_b += 1;
                    assert!(ranked.iter().all(|(_, info)| info.point[2] != b));
                }
            }
        }
    }
    tally
}

fn synthetic_bank() -> PointBank {
    let bank = PointBank::new();
    let mut rng = Rng(42);
    for index in 0..400u64 {
        let b = if index % 2 == 0 {
            legacy_b_w()
        } else {
            legacy_b_z()
        };
        let group = physical_point(&mut rng, &b, -3.0, 3.0);
        for (crossing, point) in group.crossings().into_iter().enumerate() {
            for family in FAMILIES {
                // A few records with more digits, for the digit filter.
                let digits = if index % 25 == 0 { 30 } else { 16 };
                bank.insert_record(&synthetic_record(
                    family,
                    point.clone(),
                    10 * index + crossing as u64,
                    digits,
                ))
                .unwrap();
            }
        }
    }
    bank
}

#[test]
fn mass_ratio_first_on_a_synthetic_bank() {
    let bank = synthetic_bank();
    let tally = check_ranking(&bank, 7, 1000, -3.0, 3.0);
    eprintln!("synthetic bank: {tally:?}");
    assert!(tally.with_own_b > 3000);
    assert!(tally.euclidean_other_first > 0);

    // A ratio between the two bosons: the nearer boson comes first.
    let mut rng = Rng(8);
    let near_w = &legacy_b_w() - &Rational::from((1i64, 100i64));
    let near_z = &legacy_b_z() + &Rational::from((1i64, 100i64));
    for (b, expected) in [(near_w, legacy_b_w()), (near_z, legacy_b_z())] {
        for _ in 0..200 {
            let group = physical_point(&mut rng, &b, -1.0, 2.0);
            let target = group.crossings()[1].clone();
            let ranked = bank.nearest_ranked_info(
                Family::Planar,
                &target,
                &SourceQuery::mass_ratio_first(3),
            );
            assert_eq!(ranked[0].1.point[2], expected);
            // A bound on |b - b_target| below the distance of the other boson keeps
            // only the nearer one.
            let bounded = SourceQuery {
                max_delta_b: Some(Rational::from((1i64, 10i64))),
                ..SourceQuery::mass_ratio_first(10)
            };
            let found = bank.nearest_ranked_info(Family::Planar, &target, &bounded);
            assert_eq!(found.len(), 10);
            assert!(found.iter().all(|(_, info)| info.point[2] == expected));
            // A bound of zero finds nothing at a ratio no record has.
            let none = SourceQuery {
                max_delta_b: Some(Rational::zero()),
                ..SourceQuery::mass_ratio_first(10)
            };
            assert!(
                bank.nearest_ranked_info(Family::Planar, &target, &none)
                    .is_empty()
            );
        }
    }

    // The minimum of verified digits applies to both rankings.
    let target = physical_point(&mut rng, &legacy_b_w(), 0.0, 1.0).crossings()[1].clone();
    for ranking in [Ranking::Euclidean, Ranking::MassRatioFirst] {
        let accurate = SourceQuery {
            limit: 5,
            ranking,
            min_verified_digits: 30,
            ..SourceQuery::default()
        };
        let found = bank.nearest_ranked_info(Family::Nonplanar, &target, &accurate);
        assert!(!found.is_empty());
        assert!(found.iter().all(|(_, info)| info.verified_digits >= 30));
    }
}

fn repository(relative: &str) -> PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(relative)
}

#[test]
fn mass_ratio_first_on_the_shipped_bank() {
    let bank = PointBank::new();
    for family in FAMILIES {
        bank.load(repository(&format!(
            "data/cache/{}.pphj",
            family_name(family)
        )))
        .unwrap();
    }
    let tally = check_ranking(&bank, 9, 1000, -3.0, 4.0);
    eprintln!("shipped bank: {tally:?}");
    assert!(tally.with_own_b >= 3900, "{tally:?}");
    assert!(tally.euclidean_other_first > 0, "{tally:?}");

    // The check_sa point (W, legacy parameter card), planar crossing (s, t, b): the
    // Euclidean ranking interleaves Z records, the ranking by mass ratio does not.
    let mw2 = 80.38499404477372f64.powi(2);
    let target = [
        exact(1.0e6 / mw2),
        exact(-2.95745822106593405e5 / mw2),
        legacy_b_w(),
    ];
    let euclidean = bank.nearest_ranked_info(Family::Planar, &target, &SourceQuery::euclidean(3));
    assert!(
        euclidean
            .iter()
            .any(|(_, info)| info.point[2] == legacy_b_z())
    );
    let through_trait = bank.nearest(Family::Planar, &target, 3).unwrap();
    assert!(
        through_trait
            .iter()
            .all(|record| record.point[2] == legacy_b_w())
    );
}

#[test]
#[ignore = "needs the converted legacy banks; set PPHJ_LEGACY_BANKS"]
fn mass_ratio_first_on_the_legacy_banks() {
    let directory = std::env::var_os("PPHJ_LEGACY_BANKS")
        .map(PathBuf::from)
        .expect("set PPHJ_LEGACY_BANKS");
    let bank = PointBank::new();
    for family in FAMILIES {
        bank.load_family(
            directory.join(format!("legacy_{}.pphj", family_name(family))),
            family,
        )
        .unwrap();
    }
    let tally = check_ranking(&bank, 10, 1000, -3.0, 4.0);
    eprintln!("legacy banks: {tally:?}");
    assert!(tally.with_own_b >= 3900, "{tally:?}");
}

/// The chamber key of the bank is the definition of the electroweak module's chamber,
/// sign for sign, and round-trips through its integer form.
#[test]
fn chamber_key_matches_the_electroweak_chamber() {
    use pp_hj::ew::germ::{Chamber as EwChamber, Sign};
    let code = |sign: Sign| match sign {
        Sign::Negative => -1i8,
        Sign::Positive => 1,
    };
    let mut rng = Rng(11);
    let mut compared = 0;
    for _ in 0..3000 {
        let b = match rng.below(3) {
            0 => legacy_b_w(),
            1 => legacy_b_z(),
            _ => exact(6.0 * rng.unit() - 1.0),
        };
        let group = physical_point(&mut rng, &b, -3.0, 3.0);
        for point in group.crossings() {
            for family in FAMILIES {
                let chamber = Chamber::of(family, &point);
                assert_eq!(Chamber::key_of(family, &point), chamber.key());
                assert_eq!(Chamber::from_key(chamber.key()), Some(chamber));
                assert_eq!(PointBank::chamber_of(family, &point), chamber);
                let Ok(reference) = EwChamber::of(family, &point) else {
                    continue;
                };
                let (signs, sixth) = chamber.signs();
                let expected = reference.invariant_signs().map(code);
                assert_eq!(signs, expected, "{family:?} {point:?}");
                assert_eq!(sixth, reference.root6.map(code), "{family:?} {point:?}");
                compared += 1;
            }
        }
    }
    assert!(compared > 20_000);
    assert_eq!(Chamber::from_key(u16::MAX), None);
}
