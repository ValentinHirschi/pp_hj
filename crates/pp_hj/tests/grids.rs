//! The grid's archives without the 1.6 GB download: a small grid built from the shipped
//! banks (the embedded electroweak bank, the 44-node QCD subset), split into a base and a
//! grown layer, packed full and as an overlay, installed, and the refusals (a wrong
//! SHA-256, a truncated archive, a foreign or damaged bank, an overlay of another base, an
//! archive pp_hj did not make), an interrupted installation finished, and two writers
//! merging grown QCD records at once.

use std::collections::BTreeMap;
use std::io::Write;
use std::path::{Path, PathBuf};

use pp_hj::cache::v2::BankFile;
use pp_hj::cache::{FAMILIES, PointBank, family_name};
use pp_hj::grids::{self, InstallOptions, PackOptions};
use pp_hj::masters::System;
use pp_hj::masters::banks::Mass;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn scratch(name: &str) -> PathBuf {
    let directory = std::env::temp_dir().join(format!("pp_hj_grids_{}_{name}", std::process::id()));
    if directory.exists() {
        std::fs::remove_dir_all(&directory).unwrap();
    }
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

fn sha256(path: &Path) -> String {
    use sha2::Digest;
    let bytes = std::fs::read(path).unwrap();
    sha2::Sha256::digest(&bytes).iter().map(|b| format!("{b:02x}")).collect()
}

/// Write SHA256SUMS (and a README) for the files of a grid directory, grown layer excluded.
fn seal(directory: &Path) {
    std::fs::write(directory.join("README.txt"), "a test grid\n").unwrap();
    let mut files = Vec::new();
    let mut stack = vec![PathBuf::new()];
    while let Some(relative) = stack.pop() {
        for entry in std::fs::read_dir(directory.join(&relative)).unwrap() {
            let entry = entry.unwrap();
            let name = entry.file_name().to_string_lossy().into_owned();
            let path = relative.join(&name);
            if entry.file_type().unwrap().is_dir() {
                if name != "grown" && !name.starts_with('.') {
                    stack.push(path);
                }
            } else if name != "SHA256SUMS" {
                files.push(path.to_string_lossy().into_owned());
            }
        }
    }
    files.sort();
    let text: String = files.iter().map(|f| format!("{}  {f}\n", sha256(&directory.join(f)))).collect();
    std::fs::write(directory.join("SHA256SUMS"), text).unwrap();
}

/// A grid from the shipped banks: the electroweak banks as `planar-full.pphj` and
/// `nonplanar-full.pphj`, the QCD subset in `qcd/`; with `grown`, a few records of the
/// planar and the two-loop top bank are moved from the base into the grown layer.
fn test_grid(directory: &Path, grown: bool) -> usize {
    std::fs::create_dir_all(directory.join("qcd")).unwrap();
    let shipped = repository().join("data/cache");
    let mut moved = 0;
    for family in FAMILIES {
        let name = family_name(family);
        let bank = PointBank::open(shipped.join(format!("{name}.pphj"))).unwrap();
        let infos = bank.infos(family);
        let chosen: Vec<[u8; 16]> = if grown && name == "planar" {
            infos.iter().step_by(200).map(|i| i.digest).collect()
        } else {
            Vec::new()
        };
        bank.filtered(|i| !chosen.contains(&i.digest))
            .unwrap()
            .save(family, directory.join(format!("{name}-full.pphj")))
            .unwrap();
        if !chosen.is_empty() {
            std::fs::create_dir_all(directory.join("grown")).unwrap();
            bank.filtered(|i| chosen.contains(&i.digest))
                .unwrap()
                .save(family, directory.join(format!("grown/grown_{name}.pphj")))
                .unwrap();
            moved += chosen.len();
        }
    }
    for system in System::ALL {
        for mass in Mass::ALL {
            let name = format!("{}-{}.pphj", system.name(), mass.name());
            let source = shipped.join("qcd").join(&name);
            let file = BankFile::open(&source).unwrap();
            let take: Vec<usize> = if grown && system == System::TwoLoop && mass == Mass::Top {
                (0..file.len()).step_by(11).collect()
            } else {
                Vec::new()
            };
            let keep: Vec<_> = (0..file.len())
                .filter(|i| !take.contains(i))
                .map(|i| {
                    let p = &file.index[i].head.point;
                    [p[0].clone(), p[1].clone(), p[2].clone()]
                })
                .collect();
            pp_hj::masters::release::write_subset(&file, &keep, &directory.join("qcd").join(&name)).unwrap();
            if !take.is_empty() {
                let records: Vec<_> = take.iter().map(|&i| file.record(i).unwrap()).collect();
                grids::grown::merge_qcd(&directory.join("grown"), system, mass, &records).unwrap();
                moved += take.len();
            }
        }
    }
    seal(directory);
    moved
}

/// Every record of a grid directory (base and grown layer together, the more accurate at
/// a point): `(bank kind, point text) -> record payload digest`.
fn records(directory: &Path) -> BTreeMap<(String, String), String> {
    let mut out = BTreeMap::new();
    let ew = PointBank::new();
    for path in grids_files(directory) {
        if path.contains("qcd") {
            let file = BankFile::open(&directory.join(&path)).unwrap();
            let mass = Mass::of_pp4(&file.index[0].head.point[0]).unwrap();
            for i in 0..file.len() {
                let head = &file.index[i].head;
                let key = (format!("{}-{}", file.layout.name, mass.name()), format!("{:?}", head.point));
                let payload: String = {
                    use sha2::Digest;
                    sha2::Sha256::digest(file.payload(i).unwrap()).iter().map(|b| format!("{b:02x}")).collect()
                };
                out.insert(key, format!("{}:{payload}", head.verified_digits));
            }
        } else {
            ew.load(directory.join(&path)).unwrap();
        }
    }
    for family in FAMILIES {
        for info in ew.infos(family) {
            let key = (family_name(family).to_owned(), format!("{:?}", info.point));
            let digest: String = info.digest.iter().map(|b| format!("{b:02x}")).collect();
            out.insert(key, digest);
        }
    }
    out
}

fn grids_files(directory: &Path) -> Vec<String> {
    let mut out = Vec::new();
    let mut stack = vec![PathBuf::new()];
    while let Some(relative) = stack.pop() {
        for entry in std::fs::read_dir(directory.join(&relative)).unwrap() {
            let entry = entry.unwrap();
            let name = entry.file_name().to_string_lossy().into_owned();
            if name.starts_with('.') {
                continue;
            }
            let path = relative.join(&name);
            if entry.file_type().unwrap().is_dir() {
                stack.push(path);
            } else if name.ends_with(".pphj") {
                out.push(path.to_string_lossy().into_owned());
            }
        }
    }
    out.sort();
    out
}

fn pack(directory: &Path, output: &Path, grown_only: bool, threads: u32) -> grids::PackReport {
    grids::pack(&PackOptions {
        directory: Some(directory.to_path_buf()),
        output: output.to_path_buf(),
        grown_only,
        description: Some("a test grid".into()),
        author: Some("the tests".into()),
        level: Some(3),
        threads: Some(threads),
    })
    .unwrap()
}

fn install(archive: &Path, directory: &Path, sha256: Option<&str>) -> pp_hj::Result<grids::InstallReport> {
    grids::install(
        archive.to_str().unwrap(),
        &InstallOptions { directory: Some(directory.to_path_buf()), sha256: sha256.map(str::to_owned), keep: false },
    )
}

/// Rewrite an archive: extract it, let `change` modify the files, re-pack it with tar and
/// zstd (not deterministic, not needed).
fn rewrite(archive: &Path, output: &Path, change: impl FnOnce(&Path)) {
    let work = output.with_extension("work");
    std::fs::create_dir_all(&work).unwrap();
    let decoder = zstd::stream::read::Decoder::new(std::fs::File::open(archive).unwrap()).unwrap();
    tar::Archive::new(decoder).unpack(&work).unwrap();
    let top = std::fs::read_dir(&work).unwrap().next().unwrap().unwrap().path();
    change(&top);
    let encoder = zstd::stream::write::Encoder::new(std::fs::File::create(output).unwrap(), 3).unwrap();
    let mut builder = tar::Builder::new(encoder);
    builder.append_dir_all(top.file_name().unwrap(), &top).unwrap();
    builder.into_inner().unwrap().finish().unwrap().flush().unwrap();
    std::fs::remove_dir_all(&work).unwrap();
}

/// Point SHA256SUMS and PP_HJ_GRID.json of an unpacked grid at its files again.
fn reseal(top: &Path) {
    let manifest_path = top.join("PP_HJ_GRID.json");
    let mut manifest: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&manifest_path).unwrap()).unwrap();
    for bank in manifest["banks"].as_array_mut().unwrap() {
        let path = top.join(bank["path"].as_str().unwrap());
        bank["sha256"] = sha256(&path).into();
        bank["bytes"] = std::fs::metadata(&path).unwrap().len().into();
    }
    std::fs::write(&manifest_path, serde_json::to_string_pretty(&manifest).unwrap()).unwrap();
    let sums = std::fs::read_to_string(top.join("SHA256SUMS")).unwrap();
    let text: String = sums
        .lines()
        .map(|line| {
            let path = line.split_once("  ").unwrap().1;
            format!("{}  {path}\n", sha256(&top.join(path)))
        })
        .collect();
    std::fs::write(top.join("SHA256SUMS"), text).unwrap();
}

#[test]
fn pack_and_install_round_trip_full_and_overlay() {
    let root = scratch("round_trip");
    let source = root.join("source");
    let moved = test_grid(&source, true);
    assert!(moved >= 10, "{moved}");
    let expected = records(&source);
    let before = grids::status(Some(&source)).unwrap();
    assert_eq!(before.kind, "unidentified");
    assert_eq!(before.grown_records, moved);

    // full archive: deterministic, whatever the zstd threads
    let full = root.join("test-full.tar.zst");
    let report = pack(&source, &full, false, 4);
    assert_eq!(report.kind, "full");
    assert_eq!(report.manifest.grown.records, moved);
    assert!(report.install_command.contains(&report.sha256));
    let again = root.join("again/test-full.tar.zst");
    let second = pack(&source, &again, false, 1);
    assert_eq!(second.sha256, report.sha256, "packing twice gives the same bytes");
    assert_eq!(std::fs::read(&full).unwrap(), std::fs::read(&again).unwrap());

    // installed into a fresh directory: the same records, in the base layer
    let target = root.join("installed");
    let installed = install(&full, &target, Some(&report.sha256)).unwrap();
    assert_eq!(installed.kind, "full");
    assert_eq!(installed.author.as_deref(), Some("the tests"));
    assert_eq!(installed.banks.iter().map(|b| b.added).sum::<usize>(), moved);
    let status = grids::status(Some(&target)).unwrap();
    assert_eq!(status.kind, "enhanced", "{:?}", status.problems);
    assert!(status.ok, "{:?}", status.problems);
    assert_eq!(status.grown_records, 0);
    assert_eq!(records(&target), expected);
    assert!(grids::verify(Some(&target), true).unwrap().ok);
    assert!(!target.join(".pp_hj-grids/staging").exists());

    // overlay: only the grown records, installed on the base without them
    let overlay = root.join("test-overlay.tar.zst");
    let packed = pack(&source, &overlay, true, 2);
    assert_eq!(packed.kind, "overlay");
    assert_eq!(packed.manifest.banks.iter().map(|b| b.records).sum::<usize>(), moved);
    assert_eq!(pack(&source, &root.join("again/test-overlay.tar.zst"), true, 3).sha256, packed.sha256);
    let base = root.join("base");
    test_grid(&base, true);
    std::fs::remove_dir_all(base.join("grown")).unwrap();
    assert_eq!(grids::status(Some(&base)).unwrap().grown_records, 0);
    let merged = install(&overlay, &base, None).unwrap();
    assert_eq!(merged.action, "merged");
    assert_eq!(merged.banks.iter().map(|b| b.added).sum::<usize>(), moved);
    assert_eq!(grids::status(Some(&base)).unwrap().grown_records, moved);
    assert_eq!(records(&base), expected);
    // again: nothing new
    assert_eq!(install(&overlay, &base, None).unwrap().banks.iter().map(|b| b.added).sum::<usize>(), 0);
    // on the enhanced grid made from the same base it is accepted (nothing new either)
    assert_eq!(install(&overlay, &target, None).unwrap().banks.iter().map(|b| b.added).sum::<usize>(), 0);
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn installs_refuse_what_does_not_check_out() {
    let root = scratch("refusals");
    let source = root.join("source");
    test_grid(&source, true);
    let full = root.join("test-full.tar.zst");
    let report = pack(&source, &full, false, 2);
    let overlay = root.join("test-overlay.tar.zst");
    pack(&source, &overlay, true, 2);
    let target = root.join("target");
    let nothing = |directory: &Path| {
        let status = grids::status(Some(directory)).unwrap();
        assert!(matches!(status.kind.as_str(), "none"), "{}", status.kind);
        assert!(status.banks.is_empty());
        assert!(!directory.join(".pp_hj-grids/staging").exists());
    };

    // a wrong SHA-256
    let error = install(&full, &target, Some(&"0".repeat(64))).unwrap_err();
    assert!(error.to_string().contains("SHA-256"), "{error}");
    nothing(&target);
    // a truncated archive
    let truncated = root.join("truncated.tar.zst");
    let bytes = std::fs::read(&full).unwrap();
    std::fs::write(&truncated, &bytes[..bytes.len() / 2]).unwrap();
    let error = install(&truncated, &target, None).unwrap_err();
    assert!(error.to_string().contains("damaged or truncated"), "{error}");
    nothing(&target);
    // a damaged bank whose checksums were made to match
    let damaged = root.join("damaged.tar.zst");
    rewrite(&full, &damaged, |top| {
        let path = top.join("qcd/qcd-2l-top.pphj");
        let mut data = std::fs::read(&path).unwrap();
        let n = data.len();
        data[n - 30] ^= 0xff;
        std::fs::write(&path, data).unwrap();
        reseal(top);
    });
    let error = install(&damaged, &target, None).unwrap_err();
    assert!(error.to_string().contains("foreign or damaged"), "{error}");
    nothing(&target);
    // a foreign bank: an electroweak bank in the place of a QCD bank
    let foreign = root.join("foreign.tar.zst");
    rewrite(&full, &foreign, |top| {
        std::fs::copy(top.join("planar-full.pphj"), top.join("qcd/qcd-1l-top.pphj")).unwrap();
        reseal(top);
    });
    let error = install(&foreign, &target, None).unwrap_err();
    assert!(error.to_string().contains("foreign"), "{error}");
    nothing(&target);
    // a file that is not listed, and an archive without SHA256SUMS
    let extra = root.join("extra.tar.zst");
    rewrite(&full, &extra, |top| std::fs::write(top.join("qcd/notes.txt"), "x").unwrap());
    assert!(install(&extra, &target, None).unwrap_err().to_string().contains("not listed"));
    let bare = root.join("bare.tar.zst");
    rewrite(&full, &bare, |top| std::fs::remove_file(top.join("SHA256SUMS")).unwrap());
    assert!(install(&bare, &target, None).unwrap_err().to_string().contains("SHA256SUMS"));
    nothing(&target);
    // an overlay of another base
    let other = root.join("other");
    test_grid(&other, false);
    let error = install(&overlay, &other, None).unwrap_err();
    assert!(error.to_string().contains("not the grid installed"), "{error}");
    assert_eq!(grids::status(Some(&other)).unwrap().grown_records, 0);
    // fetch checks the official identity: the test archive is not it
    let error = grids::fetch(&grids::FetchOptions {
        directory: Some(target.clone()),
        from: Some(full.clone()),
        ..Default::default()
    })
    .unwrap_err();
    assert!(error.to_string().contains("bytes, expected"), "{error}");
    nothing(&target);
    // the good archive installs
    assert_eq!(install(&full, &target, Some(&report.sha256)).unwrap().action, "installed");
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn an_interrupted_installation_is_finished_by_the_next_one() {
    let root = scratch("journal");
    let source = root.join("source");
    test_grid(&source, true);
    let full = root.join("test-full.tar.zst");
    pack(&source, &full, false, 2);
    let overlay = root.join("test-overlay.tar.zst");
    pack(&source, &overlay, true, 2);
    // an installation stopped after its checks, before the files were put into place:
    // the staged files and the journal
    let target = root.join("target");
    let staging = target.join(".pp_hj-grids/staging");
    std::fs::create_dir_all(&staging).unwrap();
    let decoder = zstd::stream::read::Decoder::new(std::fs::File::open(&full).unwrap()).unwrap();
    tar::Archive::new(decoder).unpack(&staging).unwrap();
    let top = staging.join("test-full");
    for entry in std::fs::read_dir(&top).unwrap() {
        let entry = entry.unwrap();
        std::fs::rename(entry.path(), staging.join(entry.file_name())).unwrap();
    }
    std::fs::remove_dir(&top).unwrap();
    let mut files = grids_files(&staging);
    files.extend(["PP_HJ_GRID.json".to_owned(), "README.txt".to_owned(), "SHA256SUMS".to_owned()]);
    // the first two files moved already
    for file in &files[..2] {
        let to = target.join(file);
        std::fs::create_dir_all(to.parent().unwrap()).unwrap();
        std::fs::rename(staging.join(file), to).unwrap();
    }
    std::fs::write(
        target.join(".pp_hj-grids/commit.json"),
        serde_json::json!({"files": files, "remove": []}).to_string(),
    )
    .unwrap();
    assert_eq!(grids::status(Some(&target)).unwrap().kind, "incomplete");
    // the next installation (here of the overlay) finishes it first
    let report = install(&overlay, &target, None).unwrap();
    assert!(report.notes.iter().any(|n| n.contains("interrupted")), "{:?}", report.notes);
    let status = grids::status(Some(&target)).unwrap();
    assert_eq!(status.kind, "enhanced");
    assert!(status.ok, "{:?}", status.problems);
    assert!(grids::verify(Some(&target), false).unwrap().ok);
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn concurrent_writers_lose_no_grown_records() {
    let root = scratch("concurrent");
    let layer = root.join("grown");
    let file = BankFile::open(&repository().join("data/cache/qcd/qcd-2l-bottom.pphj")).unwrap();
    let records: Vec<_> = (0..file.len()).map(|i| file.record(i).unwrap()).collect();
    // eight writers, each merging its own share of the records in small batches, at once
    std::thread::scope(|scope| {
        for writer in 0..8 {
            let records = &records;
            let layer = &layer;
            scope.spawn(move || {
                let mine: Vec<_> = records.iter().skip(writer).step_by(8).cloned().collect();
                for batch in mine.chunks(2) {
                    grids::grown::merge_qcd(layer, System::TwoLoop, Mass::Bottom, batch).unwrap();
                }
            });
        }
    });
    let merged = BankFile::open(&grids::grown::qcd_path(&layer, System::TwoLoop, Mass::Bottom)).unwrap();
    assert_eq!(merged.len(), records.len());
    merged.verify().unwrap();
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_cancelled_pack_or_install_leaves_nothing_behind() {
    use pp_hj::progress::Monitor;
    let root = scratch("cancel");
    let source = root.join("source");
    test_grid(&source, true);
    let full = root.join("test-full.tar.zst");
    let report = pack(&source, &full, false, 2);
    // a monitor cancelled before the work starts stops it at its first check
    let cancelled = Monitor::new();
    cancelled.cancel();
    let output = root.join("cancelled.tar.zst");
    let error = cancelled.run(|| {
        grids::pack(&PackOptions { directory: Some(source.clone()), ..PackOptions::new(&output) })
    });
    assert!(matches!(error, Err(pp_hj::Error::Cancelled(_))), "{error:?}");
    assert!(!output.exists());
    assert!(std::fs::read_dir(&root).unwrap().all(|e| !e.unwrap().file_name().to_string_lossy().starts_with('.')));
    let target = root.join("target");
    let error = cancelled.run(|| install(&full, &target, Some(&report.sha256)));
    assert!(matches!(error, Err(pp_hj::Error::Cancelled(_))), "{error:?}");
    let status = grids::status(Some(&target)).unwrap();
    assert_eq!(status.kind, "none");
    assert!(status.banks.is_empty());
    assert!(!target.join(".pp_hj-grids/staging").exists());
    // and the next, uninterrupted call installs it
    assert_eq!(install(&full, &target, Some(&report.sha256)).unwrap().action, "installed");
    std::fs::remove_dir_all(&root).unwrap();
}

/// The round trip of a real grid (ignored: it reads two full grids): every record of
/// `$PP_HJ_GRIDS_SOURCE` (its base and grown layers) is in `$PP_HJ_GRIDS_INSTALLED` (an
/// installation of its full pack) with the same payload, and nothing else is.
///
/// ```sh
/// PP_HJ_GRIDS_SOURCE=/grid PP_HJ_GRIDS_INSTALLED=/installed cargo test --release -p pp_hj \
///     --test grids -- --ignored the_real_grid_round_trips
/// ```
#[test]
#[ignore]
fn the_real_grid_round_trips() {
    let source = PathBuf::from(std::env::var("PP_HJ_GRIDS_SOURCE").expect("PP_HJ_GRIDS_SOURCE"));
    let installed = PathBuf::from(std::env::var("PP_HJ_GRIDS_INSTALLED").expect("PP_HJ_GRIDS_INSTALLED"));
    let expected = records(&source);
    let actual = records(&installed);
    println!("{} records in the source, {} installed", expected.len(), actual.len());
    assert_eq!(actual.len(), expected.len());
    assert!(actual == expected, "the installed records differ from the source's");
}
