//! Release packaging of the QCD point banks: splitting into assets, the shipped test
//! subset, the manifest and the checksums.
//!
//! The full banks of the grid are too large for the repository (about 4 GB for the
//! two-loop basis at both masses). They are published as release assets of at most 2 GB
//! each, listed with their SHA-256 in `QCD_MANIFEST.json` and `SHA256SUMS`; the repository
//! ships a small subset (`data/cache/qcd/`) around the validation point and the test
//! points.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

use serde::Serialize;
use sha2::{Digest, Sha256};
use symbolica::domains::rational::Rational;

use super::banks::{GridFile, Mass, grid_mh2};
use super::singular::{self, CellCensus, SingularSet};
use super::systems::System;
use crate::cache::v2::{BankFile, Layout, Writer};
use crate::{Error, Result};

/// The licence statement of the converted grid data (and of pp_hj's other QCD data,
/// `data/qcd` and `data/cache/qcd`): 0BSD, like the code, with a courtesy request to cite
/// the boundary conditions they are derived from and the work they were made for.
pub const LICENCE: &str = "0BSD (BSD Zero Clause License, as pp_hj's code); as a courtesy, please cite the boundary conditions they are derived from, LINLO_pp_hj_boundary_conditions (V. Hirschi, v1.0, 2022, UCLouvain Dataverse, doi:10.14428/DVN/046TAO), and R. Bonciani et al., arXiv:2206.10490";

/// Largest size of one release asset.
pub const MAX_ASSET_BYTES: u64 = 2_000_000_000;

/// Split `files` (sorted by `(s, t)`) into `parts` consecutive groups of about equal size
/// without splitting a line of equal `s`.
pub fn split_by_energy(files: &[GridFile], parts: usize) -> Vec<Vec<GridFile>> {
    let parts = parts.max(1);
    let mut out: Vec<Vec<GridFile>> = Vec::with_capacity(parts);
    let target = files.len().div_ceil(parts);
    let mut current: Vec<GridFile> = Vec::new();
    for file in files {
        let new_line = current.last().is_some_and(|last: &GridFile| last.point[1] != file.point[1]);
        if new_line && current.len() >= target && out.len() + 1 < parts {
            out.push(std::mem::take(&mut current));
        }
        current.push(file.clone());
    }
    if !current.is_empty() {
        out.push(current);
    }
    out
}

/// The grid point `(pp4, s, t)` of `sqrt(s)` in GeV and angle index `m` (`z = (7 + 66 m)/1400`).
pub fn grid_point(mass: Mass, sqrt_s: u32, m: u32) -> [Rational; 3] {
    let m2 = mass.mass_squared();
    let s = Rational::from(i64::from(sqrt_s) * i64::from(sqrt_s));
    let z = Rational::from((7 + 66 * i64::from(m), 1400));
    let t = -(&z * &(&s - &grid_mh2()));
    [mass.pp4(), &s / &m2, &t / &m2]
}

/// Write to `output` the records of `bank` at the given points (those present), in the
/// order of the bank. Payloads are copied unchanged.
pub fn write_subset(bank: &BankFile, points: &[[Rational; 3]], output: &Path) -> Result<usize> {
    let mut wanted: Vec<usize> = points.iter().filter_map(|p| bank.find(p)).collect();
    wanted.sort_unstable();
    wanted.dedup();
    let mut writer = Writer::create(output, &bank.layout)?;
    let texts: BTreeMap<u64, String> = bank
        .provenance_texts()
        .map(|t| (crate::cache::v2::provenance_key(t), t.to_owned()))
        .collect();
    for i in &wanted {
        let payload = bank.payload(*i)?;
        let head = bank.index[*i].head.clone();
        let text = texts
            .get(&head.provenance)
            .ok_or_else(|| Error::Cache("record without its provenance text".into()))?;
        writer.add_encoded(&payload, head, text)?;
    }
    let count = writer.len();
    writer.finish()?;
    Ok(count)
}

/// SHA-256 of a file, as hexadecimal.
pub fn sha256_file(path: &Path) -> Result<String> {
    let mut file = std::fs::File::open(path)?;
    let mut hash = Sha256::new();
    let mut buffer = vec![0u8; 1 << 22];
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hash.update(&buffer[..n]);
    }
    Ok(hash.finalize().iter().map(|b| format!("{b:02x}")).collect())
}

/// One asset of the manifest.
#[derive(Clone, Debug, Serialize)]
pub struct Asset {
    /// File name.
    pub name: String,
    /// Size in bytes.
    pub bytes: u64,
    /// SHA-256.
    pub sha256: String,
    /// System name.
    pub system: String,
    /// Registry code of the family.
    pub family_code: u16,
    /// Fingerprint of the system.
    pub fingerprint: String,
    /// Loop mass (`top`, `bottom`).
    pub mass: String,
    /// `pp4` of the records.
    pub pp4: String,
    /// Number of records.
    pub records: usize,
    /// `sqrt(s)` range of the records in GeV.
    pub sqrt_s_gev: (f64, f64),
    /// Records per verified-digit count.
    pub verified_digits: BTreeMap<u32, usize>,
    /// Records per cell of the system's singular set.
    pub cells: CellCensus,
}

/// Describe a QCD bank file for the manifest.
pub fn describe(path: &Path) -> Result<Asset> {
    let bank = BankFile::open(path)?;
    let system = System::parse(&bank.layout.name)?;
    let mut masses = std::collections::BTreeSet::new();
    let mut digits: BTreeMap<u32, usize> = BTreeMap::new();
    let mut range = (f64::INFINITY, 0f64);
    for entry in &bank.index {
        let mass = Mass::of_pp4(&entry.head.point[0])
            .ok_or_else(|| Error::Cache(format!("{}: record at an unknown mass ratio", path.display())))?;
        masses.insert(mass);
        *digits.entry(entry.head.verified_digits).or_insert(0) += 1;
        let file = GridFile {
            path: PathBuf::new(),
            point: [entry.head.point[0].clone(), entry.head.point[1].clone(), entry.head.point[2].clone()],
        };
        let e = file.sqrt_s(mass);
        range = (range.0.min(e), range.1.max(e));
    }
    if masses.len() > 1 {
        return Err(Error::Cache(format!("{}: records of both masses in one asset", path.display())));
    }
    let mass = masses.into_iter().next();
    let cells = singular::census(&bank, &mass.map_or_else(Rational::one, Mass::mass_squared));
    Ok(Asset {
        name: path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(),
        bytes: bank.size(),
        sha256: sha256_file(path)?,
        system: system.name().to_owned(),
        family_code: bank.layout.code,
        fingerprint: bank.layout.fingerprint.clone(),
        mass: mass.map_or("none", Mass::name).to_owned(),
        pp4: mass.map(|m| m.pp4().to_string()).unwrap_or_default(),
        records: bank.len(),
        sqrt_s_gev: range,
        verified_digits: digits,
        cells,
    })
}

/// The manifest of a set of QCD assets.
#[derive(Clone, Debug, Serialize)]
pub struct Manifest {
    /// Schema name.
    pub schema: String,
    /// Release tag the assets belong to.
    pub release: String,
    /// What the assets are.
    pub description: String,
    /// Bank schema version of the files.
    pub bank_schema_version: u32,
    /// The systems with their fingerprints.
    pub systems: BTreeMap<String, String>,
    /// The singular sets whose signs are the cells of the records: number of factors and
    /// fingerprint, per system.
    pub singular_sets: BTreeMap<String, (usize, String)>,
    /// Masses of the grid.
    pub grid: BTreeMap<String, String>,
    /// Provenance.
    pub provenance: String,
    /// Licence of the data.
    pub licence: String,
    /// The assets.
    pub assets: Vec<Asset>,
}

/// Describe every `*.pphj` file of `directory` and write `QCD_MANIFEST.json` and
/// `SHA256SUMS` there. Fails if an asset exceeds [`MAX_ASSET_BYTES`].
pub fn write_manifest(directory: &Path, release: &str) -> Result<Manifest> {
    let mut paths: Vec<PathBuf> = std::fs::read_dir(directory)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == crate::cache::FILE_EXTENSION))
        .collect();
    paths.sort();
    let mut assets = Vec::new();
    for path in &paths {
        let asset = describe(path)?;
        if asset.bytes > MAX_ASSET_BYTES {
            return Err(Error::InvalidInput(format!(
                "{} has {} bytes, more than the {MAX_ASSET_BYTES} allowed per asset",
                asset.name, asset.bytes
            )));
        }
        assets.push(asset);
    }
    let mut systems = BTreeMap::new();
    let mut singular_sets = BTreeMap::new();
    for system in System::ALL {
        systems.insert(system.name().to_owned(), Layout::qcd(system)?.fingerprint);
        let set = SingularSet::of(system)?;
        singular_sets.insert(system.name().to_owned(), (set.len(), set.fingerprint().to_owned()));
    }
    let grid = BTreeMap::from([
        ("MH^2 [GeV^2]".to_owned(), "15625".to_owned()),
        ("MT^2 [GeV^2]".to_owned(), "359375/12".to_owned()),
        ("MB^2 [GeV^2]".to_owned(), "441/25".to_owned()),
        ("pp4 top".to_owned(), Mass::Top.pp4().to_string()),
        ("pp4 bottom".to_owned(), Mass::Bottom.pp4().to_string()),
        (
            "points".to_owned(),
            "sqrt(s) = 129..3129 GeV step 3 and 3159..30099 GeV step 30, z = -t/(s - mH^2) = (7 + 66 m)/1400, m = 0..21"
                .to_owned(),
        ),
    ]);
    let manifest = Manifest {
        schema: "pp_hj-qcd-bank-manifest-v1".to_owned(),
        release: release.to_owned(),
        description: "Boundary values of the one- and two-loop QCD master integrals (eps^0..eps^5) on \
                      the grid of the linlo_pp_hj plugin, as pp_hj point banks of schema version 2"
            .to_owned(),
        bank_schema_version: crate::cache::v2::SCHEMA_VERSION,
        systems,
        singular_sets,
        grid,
        provenance: "Converted without loss beyond the assigned errors from the boundary grid of \
                     linlo_pp_hj (UCLouvain dataverse, files 11624-11629; arXiv:2206.10490) by \
                     pp_hj_cache qcd import-grid; error model in pp_hj::masters::banks; cells = \
                     signs of the singular set of pp_hj::masters::singular. Install into \
                     $PP_HJ_CACHE_DIR/qcd/."
            .to_owned(),
        licence: LICENCE.to_owned(),
        assets,
    };
    let text = serde_json::to_string_pretty(&manifest)
        .map_err(|e| Error::Io(std::io::Error::other(e)))?;
    std::fs::write(directory.join("QCD_MANIFEST.json"), text + "\n")?;
    let mut sums = String::new();
    for asset in &manifest.assets {
        sums.push_str(&format!("{}  {}\n", asset.sha256, asset.name));
    }
    std::fs::write(directory.join("SHA256SUMS"), sums)?;
    Ok(manifest)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_points_follow_the_grid_formula() {
        // The neighbours of the validation point used by the transport checks.
        let p = grid_point(Mass::Top, 999, 6);
        assert_eq!(p[1], Rational::from((11976012, 359375)));
        assert_eq!(p[2], Rational::from((-25819404, 2734375)));
        let q = grid_point(Mass::Top, 1002, 6);
        assert_eq!(q[1], Rational::from((12048048, 359375)));
        assert_eq!(q[2], Rational::from((-7422051, 781250)));
        assert_eq!(grid_point(Mass::Bottom, 129, 21)[0], Mass::Bottom.pp4());
    }

    #[test]
    fn splitting_keeps_lines_of_equal_energy_together() {
        let files: Vec<GridFile> = (0..10)
            .flat_map(|e| {
                (0..3).map(move |m| GridFile {
                    path: PathBuf::new(),
                    point: grid_point(Mass::Top, 129 + 3 * e, m),
                })
            })
            .collect();
        let parts = split_by_energy(&files, 3);
        assert_eq!(parts.len(), 3);
        assert_eq!(parts.iter().map(Vec::len).sum::<usize>(), 30);
        for part in &parts {
            assert_eq!(part.len() % 3, 0, "a line of equal s was split");
        }
        assert_eq!(split_by_energy(&files, 1).len(), 1);
    }
}
