//! Tests of the parser and converter for the boundary grid of the old Mathematica
//! implementation.
//!
//! The tests marked `#[ignore]` read inputs that are not part of the repository:
//!
//! * `PPHJ_LEGACY_GRIDS`: the directory holding the unpacked grids `Planar_EW1/` and
//!   `NP_EW1/` (each with `BClist/` and `Exists/`);
//! * `PPHJ_LEGACY_INVENTORY`: the directory holding `legacy_hash_Planar_EW1.m` and
//!   `legacy_hash_NP_EW1.m`, the lists `{s,t,b} -> "hash"` of the original files;
//! * `PPHJ_RUSTFLOW_FIXTURE`: RustFlow's `fixtures/gg-hg/full-systems.json` (16 grid
//!   records rendered as 100-digit decimals);
//! * `PPHJ_LEGACY_BANKS`: the directory holding `legacy_planar.pphj` and
//!   `legacy_nonplanar.pphj` written by `pp_hj_cache convert-legacy`.
//!
//! ```text
//! PPHJ_LEGACY_GRIDS=... PPHJ_LEGACY_INVENTORY=... PPHJ_RUSTFLOW_FIXTURE=... PPHJ_LEGACY_BANKS=... \
//!     cargo test --release -p pp_hj --test cache_legacy -- --ignored
//! ```

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use pp_hj::Error;
use pp_hj::cache::legacy::{
    LegacyOptions, LegacyReal, Listing, bclist_path, convert_grid, convert_grid_with_threads,
    legacy_b_w, legacy_b_z, legacy_family_name, legacy_grid_bits, legacy_provenance, legacy_record,
    parse_bclist, parse_bclist_point, parse_hash_inventory, physical_root_sheets,
};
use pp_hj::cache::{
    FAMILIES, PointBank, family_name, format_rational, json, parse_rational, record_bits,
};
use pp_hj::ew::{BoundaryRecord, BoundarySource, Family};
use pp_hj::symbolica::domains::backend::float::RoundingDirection;
use pp_hj::symbolica::domains::float::Float;
use pp_hj::symbolica::domains::integer::Integer;
use pp_hj::symbolica::domains::rational::Rational;

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, bound: usize) -> usize {
        (self.next() % bound as u64) as usize
    }
}

struct Scratch(PathBuf);

impl Scratch {
    fn new(name: &str) -> Scratch {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "pp_hj-legacy-test-{name}-{}-{}",
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&path).unwrap();
        Scratch(path)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        if let Err(error) = std::fs::remove_dir_all(&self.0) {
            eprintln!("could not remove {}: {error}", self.0.display());
        }
    }
}

fn power_of_ten(exponent: i64) -> Rational {
    let power = Rational::from(Integer::from(10u64).pow(exponent.unsigned_abs()));
    if exponent >= 0 { power } else { power.inv() }
}

/// The exact value of a decimal string such as `-12.5`, `3.4E-99` or `1.6*^-27`, and the
/// power of ten of its last written digit.
fn decimal(text: &str) -> (Rational, i64) {
    let (mantissa, exponent) = match text
        .split_once("*^")
        .or_else(|| text.split_once(['E', 'e']))
    {
        Some((mantissa, exponent)) => (mantissa, exponent.parse::<i64>().unwrap()),
        None => (text, 0),
    };
    let (integer, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits: Integer = format!("{integer}{fraction}").parse().unwrap();
    let last = exponent - fraction.len() as i64;
    (&Rational::from(digits) * &power_of_ten(last), last)
}

/// Number of digits of a decimal string from its first non-zero digit to its last digit.
fn written_digits(text: &str) -> usize {
    let mantissa = text.split(['E', 'e']).next().unwrap();
    mantissa
        .chars()
        .filter(char::is_ascii_digit)
        .skip_while(|c| *c == '0')
        .count()
}

fn abs(value: Rational) -> Rational {
    if value.is_negative() { -value } else { value }
}

/// One number of a synthetic grid file: its Mathematica text and its exact value.
fn random_number(rng: &mut Rng) -> (String, Rational) {
    let digits: String = (0..40 + rng.below(40))
        .map(|index| {
            let digit = if index == 0 {
                1 + rng.below(9)
            } else {
                rng.below(10)
            };
            char::from(b'0' + digit as u8)
        })
        .collect();
    let exponent = [0i64, 0, 0, 2, -3, -27, -103, -199][rng.below(8)];
    let negative = rng.below(2) == 0;
    let mut text = String::new();
    if negative {
        text.push('-');
    }
    text.push_str(&digits[..1]);
    text.push('.');
    text.push_str(&digits[1..]);
    text.push_str(&format!("`{}.{}", 30 + rng.below(200), rng.below(1000)));
    if exponent != 0 {
        text.push_str(&format!("*^{exponent}"));
    }
    let mut value = &Rational::from(digits.parse::<Integer>().unwrap())
        * &power_of_ten(exponent - (digits.len() as i64 - 1));
    if negative {
        value = -value;
    }
    (text, value)
}

/// A synthetic grid file in the syntax of the old implementation, with the exact values
/// of its entries.
fn synthetic_file(
    family: Family,
    point: &[Rational; 3],
    delta: &str,
    seed: u64,
) -> (String, Vec<Vec<(Rational, Rational, bool)>>) {
    let mut rng = Rng(seed);
    let u = &(&point[2] - &point[0]) - &point[1];
    let mut text = format!(
        "{{{{vv[1] -> {}, vv[2] -> {}, vv[3] -> {}, \n  vv[4] -> {}}}, {{",
        format_rational(&point[0]),
        format_rational(&point[1]),
        format_rational(&point[2]),
        format_rational(&u)
    );
    let mut rows = Vec::new();
    for order in 0..5 {
        let mut row = Vec::new();
        text.push_str(if order == 0 { "{" } else { ", \n  {" });
        for master in 0..family.dimension() {
            if master > 0 {
                text.push_str(", ");
            }
            let zero = Rational::zero();
            match rng.below(7) {
                0 => {
                    text.push('0');
                    row.push((zero.clone(), zero, true));
                }
                1 => {
                    let (number, value) = random_number(&mut rng);
                    text.push_str(&number);
                    row.push((value, zero, false));
                }
                2 => {
                    let (number, value) = random_number(&mut rng);
                    // The unit may follow on the next line, as Mathematica writes it.
                    text.push_str(&number);
                    text.push_str(if rng.below(2) == 0 { "*I" } else { "*\n     I" });
                    row.push((zero, value, false));
                }
                3 => {
                    let (number, value) = random_number(&mut rng);
                    text.push_str(&number);
                    text.push_str(" + 0``238.8767479182808*I");
                    row.push((value, zero, false));
                }
                _ => {
                    let (re_text, re) = random_number(&mut rng);
                    let (im_text, im) = random_number(&mut rng);
                    text.push_str(&re_text);
                    match im_text.strip_prefix('-') {
                        Some(unsigned) => text.push_str(&format!(" - \n    {unsigned}*I")),
                        None => text.push_str(&format!(" + {im_text}*I")),
                    }
                    row.push((re, im, false));
                }
            }
        }
        text.push('}');
        rows.push(row);
    }
    text.push_str(&format!("}}, {delta}}}\n"));
    // Break the text with line continuations at arbitrary places, including inside
    // numbers and significance marks.
    let mut wrapped = String::new();
    let mut column = 0;
    for character in text.chars() {
        if character == '\n' {
            column = 0;
        } else {
            column += 1;
            if column == 78 {
                wrapped.push_str("\\\n");
                column = 1;
            }
        }
        wrapped.push(character);
    }
    (wrapped, rows)
}

fn error_of(delta: &Rational, options: &LegacyOptions) -> (i64, Float) {
    let grid_bits = legacy_grid_bits(delta, options).unwrap();
    let step = Rational::new(Integer::one(), Integer::one() << grid_bits as u64);
    (
        grid_bits,
        Float::from_rational_round(&(delta + &step), 53, RoundingDirection::Up),
    )
}

/// Check a converted record against the exact values of its source.
fn assert_record_matches(
    record: &BoundaryRecord,
    rows: &[Vec<(Rational, Rational, bool)>],
    delta: &Rational,
    options: &LegacyOptions,
) {
    let (grid_bits, error) = error_of(delta, options);
    let half_step = Rational::new(Integer::one(), Integer::one() << (grid_bits + 1) as u64);
    assert_eq!(record.verified_digits, 24);
    assert_eq!(
        record.root_sheets,
        physical_root_sheets(record.family, &record.point)
    );
    for (order, row) in rows.iter().enumerate() {
        for (master, (re, im, exact)) in row.iter().enumerate() {
            let stored = &record.coefficients[order][master];
            assert_eq!(stored.re.prec(), record_bits(record));
            assert!(abs(&stored.re.to_rational() - re) <= half_step);
            assert!(abs(&stored.im.to_rational() - im) <= half_step);
            let stored_error = &record.errors[order][master];
            if *exact {
                assert!(stored.re.to_rational().is_zero() && stored.im.to_rational().is_zero());
                assert!(stored_error.to_rational().is_zero());
            } else {
                assert!(pp_hj::cache::float_identical(stored_error, &error));
            }
        }
    }
}

#[test]
fn a_small_grid_directory_is_converted() {
    let scratch = Scratch::new("grid");
    let family = Family::Nonplanar;
    let name = legacy_family_name(family);
    let grid = scratch.0.join(name);
    std::fs::create_dir_all(grid.join("BClist/backup")).unwrap();
    std::fs::create_dir_all(grid.join("Exists")).unwrap();
    let point =
        |s: &str, t: &str, b: Rational| [parse_rational(s).unwrap(), parse_rational(t).unwrap(), b];
    let listed_w = point("7971503245/51071474", "-2233407629/25953770", legacy_b_w());
    let listed_z = point("-2760486785/41279998", "5130094459/42294614", legacy_b_z());
    let glued_z = point("-13/7", "-5/11", legacy_b_z());
    let unlisted = point("-822276128/10925551", "5180073684/30560539", legacy_b_w());
    let anchor = point("-1/10", "-1/5", Rational::from(-1i64));
    let missing = point("3", "-1/3", legacy_b_w());
    let stray = point("5", "-2/3", legacy_b_w());
    let delta = "1.6271224168565797*^-27";
    let delta_exact = decimal(delta).0;
    let files = [
        (&listed_w, "1011194946161727751", 1u64),
        (&listed_z, "999947442728598877", 2),
        (&glued_z, "42", 3),
        (&unlisted, "6601444396281276334", 4),
        (&anchor, "2688277478788733941", 5),
    ];
    let mut expected = HashMap::new();
    let mut inventory = String::from("<|\n");
    for (point, hash, seed) in files {
        let (text, rows) = synthetic_file(family, point, delta, seed);
        std::fs::write(bclist_path(family, &grid, hash), text).unwrap();
        expected.insert(point.clone(), rows);
        inventory.push_str(&format!(
            "{{{},{},{}}}->\"{hash}\",\n",
            format_rational(&point[0]),
            format_rational(&point[1]),
            format_rational(&point[2])
        ));
    }
    // The symbolic boundary condition at the origin, as in the old grid.
    std::fs::write(
        bclist_path(family, &grid, "713435753044295829"),
        "{{vv[1] -> 0, vv[2] -> 0, vv[3] -> 0, vv[4] -> 0}, {{1, 0, -Log[-s]}, {Pi^2/6, Zeta[3], 0}}, 0}\n",
    )
    .unwrap();
    inventory.push_str("{0,0,0}->\"713435753044295829\"\n|>\n");
    let inventory_path = scratch.0.join("inventory.m");
    std::fs::write(&inventory_path, &inventory).unwrap();
    // A grid file the inventory does not know, and entries that are not grid files.
    let (stray_text, _) = synthetic_file(family, &stray, delta, 6);
    std::fs::write(bclist_path(family, &grid, "77"), stray_text).unwrap();
    std::fs::write(grid.join("BClist/notes.txt"), "not a grid file").unwrap();
    let line = |p: &[Rational; 3]| {
        format!(
            "{{{}, {}, {}}}",
            format_rational(&p[0]),
            format_rational(&p[1]),
            format_rational(&p[2])
        )
    };
    std::fs::write(
        grid.join(format!("Exists/Exists_BClist_{name}_pWlist.txt")),
        format!("{}\n{}\n", line(&listed_w), line(&missing)),
    )
    .unwrap();
    std::fs::write(
        grid.join(format!("Exists/Exists_BClist_{name}_pZlist.txt")),
        format!("{}{}\n", line(&listed_z), line(&glued_z)),
    )
    .unwrap();
    std::fs::write(
        grid.join(format!("Exists/Exists_BClist_{name}_plist.txt")),
        format!("{}\n", line(&anchor)),
    )
    .unwrap();

    let options = LegacyOptions::default();
    let bank = PointBank::new();
    let report = convert_grid(family, &grid, Some(&inventory_path), &options, &bank).unwrap();
    assert_eq!((report.files, report.converted), (6, 5));
    assert_eq!(report.skipped.len(), 1);
    assert_eq!(
        report.skipped[0].0,
        format!("BClist_{name}_p713435753044295829.txt")
    );
    assert!(report.skipped[0].1.contains("symbolic entry"));
    assert_eq!(
        report.by_listing,
        BTreeMap::from([
            (Listing::ListedW, 1),
            (Listing::ListedZ, 2),
            (Listing::Anchor, 1),
            (Listing::Unlisted, 1)
        ])
    );
    assert_eq!(
        report.exists_points,
        BTreeMap::from([("W".into(), 2), ("Z".into(), 2), ("plain".into(), 1)])
    );
    assert_eq!(
        report.glued_lines,
        BTreeMap::from([("W".into(), 0), ("Z".into(), 1), ("plain".into(), 0)])
    );
    assert_eq!(report.listed_without_file, vec![missing.clone()]);
    assert_eq!(
        report.files_not_in_inventory,
        vec![format!("BClist_{name}_p77.txt")]
    );
    assert_eq!(report.outcomes, (5, 0, 0));
    assert_eq!(
        report.delta_range,
        (1.6271224168565797e-27, 1.6271224168565797e-27)
    );
    assert_eq!(bank.len(family), 5);
    for info in bank.infos(family) {
        let record = bank.record(&info).unwrap().unwrap();
        assert_record_matches(&record, &expected[&record.point], &delta_exact, &options);
    }
    let listing_of = |point: &[Rational; 3]| {
        bank.infos(family)
            .into_iter()
            .find(|info| info.point == *point)
            .unwrap()
            .provenance
            .to_string()
    };
    assert_eq!(
        listing_of(&listed_w),
        legacy_provenance(family, Listing::ListedW, &options)
    );
    assert_eq!(
        listing_of(&glued_z),
        legacy_provenance(family, Listing::ListedZ, &options)
    );
    assert_eq!(
        listing_of(&unlisted),
        legacy_provenance(family, Listing::Unlisted, &options)
    );
    assert_eq!(
        listing_of(&anchor),
        legacy_provenance(family, Listing::Anchor, &options)
    );

    // Without an inventory every grid file of the directory is read.
    let everything = PointBank::new();
    let report = convert_grid(family, &grid, None, &options, &everything).unwrap();
    assert_eq!(
        (report.files, report.converted, report.skipped.len()),
        (7, 6, 1)
    );
    assert!(report.files_not_in_inventory.is_empty());

    // An inventory that names another point for a file is an error, as is a file of the
    // other family.
    std::fs::write(&inventory_path, "<|\n{3,-1/3,13074/5399}->\"42\"\n|>\n").unwrap();
    assert!(matches!(
        convert_grid(
            family,
            &grid,
            Some(&inventory_path),
            &options,
            &PointBank::new()
        ),
        Err(Error::InvalidInput(_))
    ));
    let (planar_text, _) = synthetic_file(Family::Planar, &listed_w, delta, 9);
    let boundary = parse_bclist(&planar_text).unwrap();
    assert!(legacy_record(Family::Planar, &boundary, "test", &options).is_ok());
    assert!(matches!(
        legacy_record(family, &boundary, "test", &options),
        Err(Error::InvalidInput(_))
    ));
}

/// The converter skips only the symbolic file of the origin. A symbolic or damaged file
/// at any other point stops the conversion with an error naming the file, instead of
/// being dropped silently.
#[test]
fn only_the_origin_file_may_be_skipped() {
    let family = Family::Planar;
    let name = legacy_family_name(family);
    let delta = "2.5*^-27";
    let origin_text = "{{vv[1] -> 0, vv[2] -> 0, vv[3] -> 0, vv[4] -> 0}, {{1, 0, -Log[-s]}, {Pi^2/6, Zeta[3], 0}}, 0}\n";
    let regular = [
        parse_rational("30").unwrap(),
        parse_rational("-10").unwrap(),
        legacy_b_w(),
    ];
    let other = [
        parse_rational("-7/3").unwrap(),
        parse_rational("-5/2").unwrap(),
        legacy_b_z(),
    ];
    let make_grid = |scratch: &Scratch, extra: Option<(&str, String)>| -> PathBuf {
        let grid = scratch.0.join(name);
        std::fs::create_dir_all(grid.join("BClist")).unwrap();
        std::fs::create_dir_all(grid.join("Exists")).unwrap();
        let (text, _) = synthetic_file(family, &regular, delta, 11);
        std::fs::write(bclist_path(family, &grid, "101"), text).unwrap();
        std::fs::write(
            bclist_path(family, &grid, "713435753044295829"),
            origin_text,
        )
        .unwrap();
        if let Some((hash, text)) = extra {
            std::fs::write(bclist_path(family, &grid, hash), text).unwrap();
        }
        grid
    };
    let options = LegacyOptions::default();

    // The origin alone is skipped, with or without an inventory.
    let scratch = Scratch::new("origin");
    let grid = make_grid(&scratch, None);
    let report = convert_grid(family, &grid, None, &options, &PointBank::new()).unwrap();
    assert_eq!((report.converted, report.skipped.len()), (1, 1));
    let inventory = scratch.0.join("inventory.m");
    std::fs::write(
        &inventory,
        "<|\n{30,-10,13074/5399}->\"101\",\n{0,0,0}->\"713435753044295829\"\n|>\n",
    )
    .unwrap();
    let report =
        convert_grid(family, &grid, Some(&inventory), &options, &PointBank::new()).unwrap();
    assert_eq!((report.converted, report.skipped.len()), (1, 1));
    assert_eq!(
        parse_bclist_point(origin_text).unwrap(),
        [Rational::zero(), Rational::zero(), Rational::zero()]
    );

    // Symbolic entries at another point.
    let symbolic = format!(
        "{{{{vv[1] -> -7/3, vv[2] -> -5/2, vv[3] -> 14631/7775, vv[4] -> {}}}, {{{{1, Log[2], 0}}}}, 0}}\n",
        format_rational(&(&(&other[2] - &other[0]) - &other[1]))
    );
    // A regular file cut short and a file with junk in a number.
    let (whole, _) = synthetic_file(family, &other, delta, 12);
    let cut = whole[..whole.len() / 2].to_owned();
    let junk = whole.replacen("*^", "*^x", 1);
    for (label, text) in [("symbolic", symbolic), ("truncated", cut), ("junk", junk)] {
        let scratch = Scratch::new(label);
        let grid = make_grid(&scratch, Some(("202", text)));
        let bank = PointBank::new();
        match convert_grid(family, &grid, None, &options, &bank) {
            Err(Error::InvalidInput(message)) => {
                assert!(
                    message.contains(&format!("BClist_{name}_p202.txt")),
                    "{label}: {message}"
                )
            }
            Err(other) => panic!("{label}: unexpected error {other}"),
            Ok(report) => panic!("{label}: accepted, skipped {:?}", report.skipped),
        }
    }

    // An inventory that lists the symbolic file at another point does not make it the
    // origin file.
    let scratch = Scratch::new("listed");
    let grid = make_grid(&scratch, None);
    let inventory = scratch.0.join("inventory.m");
    std::fs::write(
        &inventory,
        "<|\n{30,-10,13074/5399}->\"101\",\n{1,0,0}->\"713435753044295829\"\n|>\n",
    )
    .unwrap();
    assert!(matches!(
        convert_grid(family, &grid, Some(&inventory), &options, &PointBank::new()),
        Err(Error::InvalidInput(_))
    ));
}

/// The conversion runs on a pool of the requested size, with the same result as on the
/// ambient pool; zero threads are refused.
#[test]
fn conversion_takes_an_explicit_thread_count() {
    let family = Family::Nonplanar;
    let scratch = Scratch::new("threads");
    let grid = scratch.0.join(legacy_family_name(family));
    std::fs::create_dir_all(grid.join("BClist")).unwrap();
    for index in 0..6u64 {
        let s = Rational::from((30 + 7 * index as i64, 1i64));
        let t = Rational::from((-1 - 3 * index as i64, 2i64));
        let point = [s, t, legacy_b_w()];
        let (text, _) = synthetic_file(family, &point, "1.0*^-27", 40 + index);
        std::fs::write(
            bclist_path(family, &grid, &format!("{}", 500 + index)),
            text,
        )
        .unwrap();
    }
    let options = LegacyOptions::default();
    assert!(matches!(
        convert_grid_with_threads(family, &grid, None, &options, &PointBank::new(), 0),
        Err(Error::InvalidInput(_))
    ));
    let serial = PointBank::new();
    convert_grid_with_threads(family, &grid, None, &options, &serial, 1).unwrap();
    let parallel = PointBank::new();
    let report = convert_grid_with_threads(family, &grid, None, &options, &parallel, 3).unwrap();
    assert_eq!(report.converted, 6);
    let (a, b) = (serial.infos(family), parallel.infos(family));
    assert_eq!(a.len(), 6);
    assert!(a.iter().zip(&b).all(|(x, y)| x.digest == y.digest));
}

#[test]
fn guard_bits_set_the_stored_precision() {
    let point = [
        parse_rational("30").unwrap(),
        parse_rational("-10").unwrap(),
        legacy_b_w(),
    ];
    let delta = "8.2*^-27";
    let (text, rows) = synthetic_file(Family::Planar, &point, delta, 17);
    let boundary = parse_bclist(&text).unwrap();
    assert!(matches!(boundary.delta, LegacyReal::Inexact(_)));
    let delta = decimal(delta).0;
    for guard_bits in [8, 24, 60] {
        let options = LegacyOptions {
            guard_bits,
            digits_cap: 24,
        };
        // 8.2e-27 lies between 2^-87 and 2^-86.
        assert_eq!(
            legacy_grid_bits(&delta, &options).unwrap(),
            i64::from(guard_bits) + 87
        );
        let record = legacy_record(Family::Planar, &boundary, "test", &options).unwrap();
        assert_record_matches(&record, &rows, &delta, &options);
        pp_hj::cache::validate_record(&record).unwrap();
    }
    // A cap below the accuracy of the data limits the claim.
    let capped = legacy_record(
        Family::Planar,
        &boundary,
        "test",
        &LegacyOptions {
            guard_bits: 24,
            digits_cap: 10,
        },
    )
    .unwrap();
    assert_eq!(capped.verified_digits, 10);
}

fn environment(name: &str) -> PathBuf {
    std::env::var_os(name)
        .map(PathBuf::from)
        .unwrap_or_else(|| panic!("set {name} (see the header of this file)"))
}

fn inventory(family: Family) -> Vec<([Rational; 3], String)> {
    let path = environment("PPHJ_LEGACY_INVENTORY")
        .join(format!("legacy_hash_{}.m", legacy_family_name(family)));
    parse_hash_inventory(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn legacy_family(name: &str) -> Family {
    FAMILIES
        .into_iter()
        .find(|&family| legacy_family_name(family) == name)
        .unwrap()
}

#[test]
#[ignore = "needs the old grid and RustFlow's fixture; see the header of this file"]
fn parser_reproduces_every_digit_of_the_rustflow_fixture() {
    let grids = environment("PPHJ_LEGACY_GRIDS");
    let fixture: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(environment("PPHJ_RUSTFLOW_FIXTURE")).unwrap(),
    )
    .unwrap();
    let hashes: HashMap<Family, HashMap<[Rational; 3], String>> = FAMILIES
        .into_iter()
        .map(|family| (family, inventory(family).into_iter().collect()))
        .collect();
    let options = LegacyOptions::default();
    let cases = fixture["cases"].as_array().unwrap();
    assert_eq!(cases.len(), 16);
    let mut compared = 0;
    let mut full_precision = 0;
    for case in cases {
        let label = case["label"].as_str().unwrap();
        let family = legacy_family(case["family"].as_str().unwrap());
        let start: Vec<Rational> = case["start"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| parse_rational(x.as_str().unwrap()).unwrap())
            .collect();
        let start = <[Rational; 3]>::try_from(start).unwrap();
        let hash = hashes[&family]
            .get(&start)
            .unwrap_or_else(|| panic!("{label}: point not in the inventory"));
        let path = bclist_path(family, &grids.join(legacy_family_name(family)), hash);
        let boundary = parse_bclist(&std::fs::read_to_string(&path).unwrap()).unwrap();
        assert_eq!(boundary.point, start, "{label}");
        assert_eq!(
            boundary.delta.to_rational(),
            decimal(case["source_delta"].as_str().unwrap()).0,
            "{label}: delta"
        );
        let germs: Vec<bool> = case["source_root_germs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|germ| match germ.as_str().unwrap() {
                "principal" => false,
                "opposite_principal" => true,
                other => panic!("unknown germ {other}"),
            })
            .collect();
        assert_eq!(
            physical_root_sheets(family, &start),
            germs,
            "{label}: root sheets"
        );
        let record = legacy_record(family, &boundary, "fixture comparison", &options).unwrap();
        assert_eq!(
            u64::from(record.verified_digits),
            case["source_verified_digits_cap"].as_u64().unwrap()
        );
        let values = case["source_values"].as_array().unwrap();
        assert_eq!(values.len(), 5);
        for (order, row) in values.iter().enumerate() {
            let row = row.as_array().unwrap();
            assert_eq!(row.len(), family.dimension());
            for (master, entry) in row.iter().enumerate() {
                let parsed = &boundary.rows[order][master];
                let stored = &record.coefficients[order][master];
                let mut distance_squared = Rational::zero();
                for (key, part, converted) in [
                    ("real", &parsed.re, &stored.re),
                    ("imaginary", &parsed.im, &stored.im),
                ] {
                    let text = entry[key].as_str().unwrap();
                    let (reference, last_digit) = decimal(text);
                    let exact = part.to_rational();
                    let difference = abs(&exact - &reference);
                    if reference.is_zero() {
                        assert!(exact.is_zero(), "{label} [{order}][{master}] {key}: {text}");
                    } else {
                        // The reference has 100 significant digits (trailing zeros may
                        // not be written): agreement to half a unit of the 100th digit.
                        let leading = last_digit + written_digits(text) as i64 - 1;
                        let half_unit = &power_of_ten(leading - 99) * &Rational::from((1i64, 2i64));
                        assert!(
                            difference <= half_unit,
                            "{label} [{order}][{master}] {key}: {text}"
                        );
                        if written_digits(text) == 100 {
                            full_precision += 1;
                        }
                    }
                    // The same value through the floating-point route, at 400 bits.
                    let float = part.to_float(400).to_rational();
                    assert!(
                        abs(&float - &exact) * Rational::from(Integer::one() << 399u64)
                            <= abs(exact.clone())
                    );
                    let rounded = &converted.to_rational() - &reference;
                    distance_squared += &(&rounded * &rounded);
                    compared += 1;
                }
                // The converted record agrees with the reference within its own error.
                let error = record.errors[order][master].to_rational();
                assert!(
                    distance_squared <= &error * &error,
                    "{label} [{order}][{master}]"
                );
                let reference_error =
                    decimal(case["source_errors"][order][master].as_str().unwrap()).0;
                assert_eq!(
                    error.is_zero(),
                    reference_error.is_zero(),
                    "{label} [{order}][{master}]: exactness"
                );
            }
        }
    }
    assert_eq!(compared, 2 * 4360);
    assert!(
        full_precision > 5000,
        "{full_precision} parts were compared to 100 digits"
    );
}

fn legacy_banks() -> PointBank {
    let directory = environment("PPHJ_LEGACY_BANKS");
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
#[ignore = "needs the converted legacy banks and the inventories; see the header of this file"]
fn converted_points_equal_the_legacy_inventory() {
    let bank = legacy_banks();
    let origin = [Rational::zero(), Rational::zero(), Rational::zero()];
    for (family, files, w, z) in [
        (Family::Planar, 32_690, 16_392, 16_296),
        (Family::Nonplanar, 32_688, 16_390, 16_296),
    ] {
        let listed = inventory(family);
        assert_eq!(listed.len(), files);
        let mut expected: HashSet<[Rational; 3]> =
            listed.into_iter().map(|(point, _)| point).collect();
        assert_eq!(expected.len(), files, "inventory points are distinct");
        // The one documented exception: the symbolic boundary condition at the origin.
        assert!(expected.remove(&origin));
        let infos = bank.infos(family);
        let converted: HashSet<[Rational; 3]> =
            infos.iter().map(|info| info.point.clone()).collect();
        assert_eq!(converted.len(), infos.len(), "one record per point");
        assert_eq!(converted, expected);
        let by_b = bank.stats(family).by_b();
        assert_eq!(by_b[&legacy_b_w()], w);
        assert_eq!(by_b[&legacy_b_z()], z);
        assert_eq!(by_b.len(), 3, "W, Z and the Euclidean base point");
        for info in &infos {
            assert_eq!(info.verified_digits, 24);
            assert!(info.max_error < 2.3e-26 && info.max_error > 0.0);
            assert_eq!(info.root_sheets, physical_root_sheets(family, &info.point));
            assert!(
                info.provenance
                    .starts_with("Legacy higgsew Mathematica boundary grid")
            );
        }
    }
}

#[test]
#[ignore = "needs the converted legacy banks; see the header of this file"]
fn legacy_records_agree_with_the_native_seeds() {
    let bank = legacy_banks();
    let seeds = json::read_bundle_file(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/seeds/boundaries.json.gz"),
    )
    .unwrap();
    assert_eq!(seeds.len(), 16);
    let mut compared = 0;
    let mut largest = 0f64;
    for seed in &seeds {
        let old = bank
            .get(seed.family, &seed.point, &seed.root_sheets)
            .unwrap()
            .unwrap_or_else(|| panic!("no legacy record at the seed point {:?}", seed.point));
        for order in 0..5 {
            for master in 0..seed.family.dimension() {
                let (a, b) = (
                    &old.coefficients[order][master],
                    &seed.coefficients[order][master],
                );
                let re = &a.re.to_rational() - &b.re.to_rational();
                let im = &a.im.to_rational() - &b.im.to_rational();
                let distance_squared = &(&re * &re) + &(&im * &im);
                let bound = &old.errors[order][master].to_rational()
                    + &seed.errors[order][master].to_rational();
                assert!(
                    distance_squared <= &bound * &bound,
                    "{:?} [{order}][{master}] differs by {:e}",
                    seed.point,
                    distance_squared.to_f64().sqrt()
                );
                largest = largest.max(distance_squared.to_f64().sqrt());
                compared += 1;
            }
        }
    }
    assert_eq!(compared, 4360);
    // The agreement is better than the stored error estimates (1e-27 to 2e-26) require:
    // the largest difference found when this test was written was 1.6e-28.
    assert!(largest < 1.0e-27, "largest difference {largest:e}");
    println!("largest |legacy - native| over 4360 coefficients: {largest:e}");
}
