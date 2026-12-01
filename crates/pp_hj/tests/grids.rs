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
        grown: None,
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
    // on the enhanced grid made from the same base it is accepted (nothing new either), and
    // no grown file is written for it
    assert_eq!(install(&overlay, &target, None).unwrap().banks.iter().map(|b| b.added).sum::<usize>(), 0);
    assert!(grids_files(&target).iter().all(|f| !f.starts_with("grown")), "{:?}", grids_files(&target));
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
    let error = install(&extra, &target, None).unwrap_err().to_string();
    assert!(error.contains("no such file") || error.contains("not listed"), "{error}");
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
        serde_json::json!({"files": files, "previous": []}).to_string(),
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

/// Write a `.tar.zst` with the given entries under `top/` as they are (any names, sizes and
/// order), zstd at `window_log`.
fn craft(output: &Path, top: &str, entries: &[(&str, Option<&[u8]>)], window_log: u32) {
    let file = std::fs::File::create(output).unwrap();
    let mut encoder = zstd::stream::write::Encoder::new(file, 3).unwrap();
    encoder.set_parameter(zstd::zstd_safe::CParameter::WindowLog(window_log)).unwrap();
    if window_log > 27 {
        encoder.set_parameter(zstd::zstd_safe::CParameter::EnableLongDistanceMatching(true)).unwrap();
    }
    let mut builder = tar::Builder::new(encoder);
    let mut header = tar::Header::new_gnu();
    header.set_entry_type(tar::EntryType::Directory);
    header.set_size(0);
    header.set_mode(0o755);
    builder.append_data(&mut header, format!("{top}/"), std::io::empty()).unwrap();
    for (name, content) in entries {
        let mut header = tar::Header::new_gnu();
        match content {
            None => {
                header.set_entry_type(tar::EntryType::Directory);
                header.set_size(0);
                header.set_mode(0o755);
                builder.append_data(&mut header, format!("{top}/{name}/"), std::io::empty()).unwrap();
            }
            Some(bytes) => {
                header.set_entry_type(tar::EntryType::Regular);
                header.set_size(bytes.len() as u64);
                header.set_mode(0o644);
                builder.append_data(&mut header, format!("{top}/{name}"), *bytes).unwrap();
            }
        }
    }
    builder.into_inner().unwrap().finish().unwrap().flush().unwrap();
}

/// Nothing of an archive was installed into `target`: no grid, no grown layer, no file
/// outside the work directory, no staging.
fn untouched(target: &Path) {
    let status = grids::status(Some(target)).unwrap();
    assert_eq!(status.kind, "none", "{:?}", status.problems);
    let names: Vec<String> = std::fs::read_dir(target)
        .map(|d| d.flatten().map(|e| e.file_name().to_string_lossy().into_owned()).collect())
        .unwrap_or_default();
    assert!(names.iter().all(|n| n == ".pp_hj-grids"), "{names:?}");
    assert!(!target.join(".pp_hj-grids/staging").exists());
}

#[test]
fn untrusted_archives_are_refused_before_anything_is_written() {
    let root = scratch("untrusted");
    let target = root.join("target");
    let sums = |files: &[(&str, &[u8])]| -> Vec<u8> {
        use sha2::Digest;
        files
            .iter()
            .map(|(name, bytes)| {
                let sum: String = sha2::Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect();
                format!("{sum}  {name}\n")
            })
            .collect::<String>()
            .into_bytes()
    };
    let readme = b"a grid\n".as_slice();
    // (what, entries (a directory: None), what the error says)
    type Case<'a> = (&'a str, Vec<(&'a str, Option<Vec<u8>>)>, &'a str);
    let cases: Vec<Case> = vec![
        ("dotfile", vec![(".bashrc", Some(b"echo".to_vec()))], "refused"),
        ("work directory", vec![(".pp_hj-grids", None), (".pp_hj-grids/commit.json", Some(b"{}".to_vec()))], "refused"),
        ("grown file in a full grid", vec![("grown", None), ("grown/evil.txt", Some(b"x".to_vec()))], "refused"),
        ("case collision", vec![("README.txt", Some(readme.to_vec())), ("readme.txt", Some(readme.to_vec()))], "refused"),
        ("upper-case bank", vec![("planar-full.PPHJ", Some(b"x".to_vec()))], "refused"),
        ("bank in a subdirectory", vec![("sub", None), ("sub/planar-full.pphj", Some(b"x".to_vec()))], "refused"),
        ("directory and file of one name", vec![("qcd", None), ("qcd", Some(b"x".to_vec()))], "refused"),
        ("oversized metadata", vec![("README.txt", Some(vec![b'x'; (2 << 20) as usize]))], "allowed"),
        (
            "unlisted file after SHA256SUMS",
            vec![("SHA256SUMS", Some(sums(&[("README.txt", readme)]))), ("GRID_MANIFEST.json", Some(b"{}".to_vec()))],
            "not listed",
        ),
    ];
    for (what, entries, expected) in &cases {
        let archive = root.join(format!("{}.tar.zst", what.replace(' ', "-")));
        let entries: Vec<(&str, Option<&[u8]>)> = entries.iter().map(|(n, c)| (*n, c.as_deref())).collect();
        craft(&archive, "evil", &entries, 23);
        let error = install(&archive, &target, None).unwrap_err().to_string();
        assert!(error.contains(expected), "{what}: {error}");
        untouched(&target);
    }
    // a top directory with a terminal escape in its name
    let archive = root.join("escape.tar.zst");
    craft(&archive, "evil\x1b[31mRED", &[("README.txt", Some(readme))], 23);
    let error = install(&archive, &target, None).unwrap_err().to_string();
    assert!(error.contains("not a plain relative path"), "{error}");
    untouched(&target);
    // too many entries
    let many: Vec<String> = (0..70).map(|i| format!("planar-x{i}.pphj")).collect();
    let entries: Vec<(&str, Option<&[u8]>)> = many.iter().map(|n| (n.as_str(), Some(b"x".as_slice()))).collect();
    let archive = root.join("many.tar.zst");
    craft(&archive, "evil", &entries, 23);
    assert!(install(&archive, &target, None).unwrap_err().to_string().contains("entries"));
    untouched(&target);
    // a zstd window beyond 128 MiB
    let archive = root.join("window.tar.zst");
    craft(&archive, "evil", &[("README.txt", Some(readme))], 30);
    let error = install(&archive, &target, None).unwrap_err().to_string();
    assert!(error.contains("damaged or truncated"), "{error}");
    untouched(&target);
    std::fs::remove_dir_all(&root).unwrap();
}

/// A version-2 bank file with the given records (encoded as they are, claims included).
fn write_v2(path: &Path, system: System, records: &[pp_hj::cache::v2::Record]) {
    let layout = pp_hj::cache::v2::Layout::qcd(system).unwrap();
    let mut writer = pp_hj::cache::v2::Writer::create(path, &layout).unwrap();
    for record in records {
        let (payload, head) = pp_hj::cache::v2::encode(&layout, record).unwrap();
        writer.add_encoded(&payload, head, &record.provenance).unwrap();
    }
    writer.finish().unwrap();
}

#[test]
fn banks_are_decoded_and_checked_before_installation() {
    let root = scratch("banks");
    let source = root.join("source");
    test_grid(&source, true);
    let full = root.join("test-full.tar.zst");
    pack(&source, &full, false, 2);
    let overlay = root.join("test-overlay.tar.zst");
    pack(&source, &overlay, true, 2);
    let target = root.join("target");
    let refused = |archive: &Path, expected: &str| {
        let error = install(archive, &target, None).unwrap_err().to_string();
        assert!(error.contains(expected), "{}: {error}", archive.display());
        untouched(&target);
    };
    let shipped = repository().join("data/cache/qcd");
    let top = BankFile::open(&shipped.join("qcd-2l-top.pphj")).unwrap();
    let bottom = BankFile::open(&shipped.join("qcd-2l-bottom.pphj")).unwrap();
    // a record's payload damaged in the middle of the file, footer and checksums intact
    let damaged = root.join("damaged-payload.tar.zst");
    rewrite(&full, &damaged, |top_dir| {
        let path = top_dir.join("qcd/qcd-1l-top.pphj");
        let mut data = std::fs::read(&path).unwrap();
        let middle = data.len() / 2;
        data[middle] ^= 0x01;
        std::fs::write(&path, data).unwrap();
        reseal(top_dir);
    });
    refused(&damaged, "foreign or damaged");
    // the top bank in the bottom slot
    let swapped = root.join("swapped.tar.zst");
    rewrite(&full, &swapped, |top_dir| {
        std::fs::copy(top_dir.join("qcd/qcd-2l-top.pphj"), top_dir.join("qcd/qcd-2l-bottom.pphj")).unwrap();
        reseal(top_dir);
    });
    refused(&swapped, "mass ratio");
    // a bank with records at both masses
    let mixed = root.join("mixed.tar.zst");
    let pair = [top.record(0).unwrap(), bottom.record(0).unwrap()];
    rewrite(&full, &mixed, |top_dir| {
        write_v2(&top_dir.join("qcd/qcd-2l-top.pphj"), System::TwoLoop, &pair);
        reseal(top_dir);
    });
    refused(&mixed, "mass ratio");
    // a full grid without banks
    let empty = root.join("empty.tar.zst");
    rewrite(&full, &empty, |top_dir| {
        for path in grids_files(top_dir) {
            std::fs::remove_file(top_dir.join(path)).unwrap();
        }
        let manifest_path = top_dir.join("PP_HJ_GRID.json");
        let mut manifest: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&manifest_path).unwrap()).unwrap();
        manifest["banks"] = serde_json::json!([]);
        std::fs::write(&manifest_path, serde_json::to_string(&manifest).unwrap()).unwrap();
        let sums: String = ["PP_HJ_GRID.json", "README.txt"]
            .iter()
            .map(|f| format!("{}  {f}\n", sha256(&top_dir.join(f))))
            .collect();
        std::fs::write(top_dir.join("SHA256SUMS"), sums).unwrap();
    });
    refused(&empty, "no bank");
    // an overlay record claiming more digits than its errors support (35 for ~21), at a
    // point of the base: refused by install, by merge_qcd, and by pack from a grown layer
    let mut forged = top.record(0).unwrap();
    forged.verified_digits = 35;
    forged.provenance = "forged high digits".into();
    let forged_overlay = root.join("forged.tar.zst");
    let forged_record = forged.clone();
    rewrite(&overlay, &forged_overlay, |top_dir| {
        write_v2(&top_dir.join("grown/qcd/qcd-2l-top.pphj"), System::TwoLoop, std::slice::from_ref(&forged_record));
        reseal(top_dir);
    });
    let base = root.join("base");
    test_grid(&base, true);
    std::fs::remove_dir_all(base.join("grown")).unwrap();
    let error = install(&forged_overlay, &base, None).unwrap_err().to_string();
    assert!(error.contains("foreign or damaged"), "{error}");
    assert!(!base.join("grown").join("qcd").exists());
    assert!(grids::grown::merge_qcd(&base.join("grown"), System::TwoLoop, Mass::Top, std::slice::from_ref(&forged)).is_err());
    let layer = base.join("grown/qcd");
    std::fs::create_dir_all(&layer).unwrap();
    write_v2(&layer.join("qcd-2l-top.pphj"), System::TwoLoop, std::slice::from_ref(&forged));
    let error = grids::pack(&PackOptions { directory: Some(base.clone()), ..PackOptions::new(root.join("forged-pack.tar.zst")) })
        .unwrap_err()
        .to_string();
    assert!(error.contains("accuracy claim"), "{error}");
    assert!(!root.join("forged-pack.tar.zst").exists());
    std::fs::remove_dir_all(base.join("grown")).unwrap();
    // an overlay whose second bank is empty: nothing merged, the grown layer as it was
    let partial = root.join("partial.tar.zst");
    rewrite(&overlay, &partial, |top_dir| {
        write_v2(&top_dir.join("grown/qcd/qcd-2l-bottom.pphj"), System::TwoLoop, &[]);
        let manifest_path = top_dir.join("PP_HJ_GRID.json");
        let mut manifest: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(&manifest_path).unwrap()).unwrap();
        manifest["banks"].as_array_mut().unwrap().push(serde_json::json!({
            "path": "grown/qcd/qcd-2l-bottom.pphj", "family": "qcd-2l", "mass": "bottom", "records": 0,
            "base_records": 0, "added": 0, "bytes": 0, "sha256": "0".repeat(64)}));
        std::fs::write(&manifest_path, serde_json::to_string(&manifest).unwrap()).unwrap();
        let mut sums = std::fs::read_to_string(top_dir.join("SHA256SUMS")).unwrap();
        sums.push_str(&format!("{}  grown/qcd/qcd-2l-bottom.pphj\n", "0".repeat(64)));
        std::fs::write(top_dir.join("SHA256SUMS"), sums).unwrap();
        reseal(top_dir);
    });
    let error = install(&partial, &base, None).unwrap_err().to_string();
    assert!(error.contains("no record"), "{error}");
    assert!(!base.join("grown").exists() || grids_files(&base.join("grown")).is_empty());
    assert!(!base.join(".pp_hj-grids/staging").exists());
    // a full installation that would have to replace a directory: refused before anything
    // moves, the installed grid as it was
    let installed = root.join("installed");
    install(&full, &installed, None).unwrap();
    let before = records(&installed);
    let sums_before = std::fs::read(installed.join("SHA256SUMS")).unwrap();
    std::fs::remove_file(installed.join("qcd/qcd-1l-top.pphj")).unwrap();
    std::fs::create_dir(installed.join("qcd/qcd-1l-top.pphj")).unwrap();
    let error = install(&full, &installed, None).unwrap_err().to_string();
    assert!(error.contains("in the way"), "{error}");
    assert_eq!(std::fs::read(installed.join("SHA256SUMS")).unwrap(), sums_before);
    assert!(installed.join("qcd/qcd-2l-top.pphj").is_file());
    assert_eq!(records(&installed).len(), before.len() - before.keys().filter(|(k, _)| k == "qcd-1l-top").count());
    assert!(!installed.join(".pp_hj-grids/staging").exists());
    assert!(!installed.join(".pp_hj-grids/commit.json").exists());
    std::fs::remove_dir_all(&root).unwrap();
}

/// A one-thread HTTP server of `files` (path without query -> bytes), for the tests of URL
/// installations. Returns its port.
fn serve(files: std::sync::Arc<std::sync::Mutex<BTreeMap<String, Vec<u8>>>>) -> u16 {
    use std::io::{BufRead, BufReader};
    let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let port = listener.local_addr().unwrap().port();
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            let Ok(mut stream) = stream else { continue };
            let mut reader = BufReader::new(stream.try_clone().unwrap());
            let mut request = String::new();
            if reader.read_line(&mut request).is_err() {
                continue;
            }
            loop {
                let mut line = String::new();
                if reader.read_line(&mut line).unwrap_or(0) == 0 || line == "\r\n" {
                    break;
                }
            }
            let path = request.split_whitespace().nth(1).unwrap_or("/").split('?').next().unwrap_or("/").to_owned();
            let body = files.lock().unwrap().get(&path).cloned();
            let response = match body {
                Some(body) => {
                    let mut out = format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n", body.len()).into_bytes();
                    out.extend(body);
                    out
                }
                None => b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n".to_vec(),
            };
            let _ = stream.write_all(&response);
        }
    });
    port
}

#[test]
fn urls_are_checked_and_their_downloads_kept_apart() {
    if std::process::Command::new("curl").arg("--version").output().is_err() {
        eprintln!("no curl; skipped");
        return;
    }
    let root = scratch("urls");
    let source = root.join("source");
    test_grid(&source, true);
    let first = root.join("first.tar.zst");
    pack(&source, &first, false, 2);
    let other = root.join("other");
    test_grid(&other, false);
    let second = root.join("second.tar.zst");
    pack(&other, &second, false, 2);
    let files = std::sync::Arc::new(std::sync::Mutex::new(BTreeMap::new()));
    files.lock().unwrap().insert("/a/grid.tar.zst".to_owned(), std::fs::read(&first).unwrap());
    files.lock().unwrap().insert("/b/grid.tar.zst".to_owned(), std::fs::read(&second).unwrap());
    files.lock().unwrap().insert("/bad/x.tar.zst".to_owned(), b"not an archive".to_vec());
    let port = serve(files.clone());
    let target = root.join("target");
    let url = |path: &str| format!("http://127.0.0.1:{port}{path}");
    // a query string is no obstacle; the archive is not kept
    let report = grids::install(
        &url("/a/grid.tar.zst?token=abc"),
        &InstallOptions { directory: Some(target.clone()), sha256: None, keep: true },
    )
    .unwrap();
    let first_sha = report.archive.as_ref().unwrap().sha256.clone();
    // the same file name at another URL is another download
    let report = grids::install(&url("/b/grid.tar.zst"), &InstallOptions { directory: Some(target.clone()), ..Default::default() }).unwrap();
    assert_ne!(report.archive.as_ref().unwrap().sha256, first_sha);
    assert_eq!(report.archive.as_ref().unwrap().sha256, sha256(&second));
    // a failed installation does not keep its download: the fixed file is fetched anew
    assert!(grids::install(&url("/bad/x.tar.zst"), &InstallOptions { directory: Some(target.clone()), ..Default::default() }).is_err());
    files.lock().unwrap().insert("/bad/x.tar.zst".to_owned(), std::fs::read(&first).unwrap());
    grids::install(&url("/bad/x.tar.zst"), &InstallOptions { directory: Some(target.clone()), ..Default::default() }).unwrap();
    // only http(s), and no option smuggled into curl
    for bad in ["file:///etc/hosts", "-V", "ftp://127.0.0.1/x.tar.zst"] {
        assert!(grids::install(bad, &InstallOptions { directory: Some(target.clone()), ..Default::default() }).is_err(), "{bad}");
        let fetched = grids::fetch(&grids::FetchOptions { directory: Some(root.join("fetch")), url: Some(bad.into()), ..Default::default() });
        assert!(fetched.unwrap_err().to_string().contains("http"), "{bad}");
    }
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn two_packs_to_one_output_both_succeed() {
    let root = scratch("two_packs");
    let source = root.join("source");
    test_grid(&source, true);
    let output = root.join("out/grid.tar.zst");
    let reports: Vec<grids::PackReport> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..2).map(|_| scope.spawn(|| pack(&source, &output, false, 1))).collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    assert_eq!(reports[0].sha256, reports[1].sha256);
    assert_eq!(sha256(&output), reports[0].sha256);
    let names: Vec<String> =
        std::fs::read_dir(root.join("out")).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    assert_eq!(names, ["grid.tar.zst"], "nothing but the archive is left");
    std::fs::remove_dir_all(&root).unwrap();
}

/// A pack that waits for the grown layer while another base is installed packs the base it
/// started with, under that base's digest (the install waits for it).
#[test]
fn a_pack_keeps_the_base_it_started_with() {
    let root = scratch("pack_race");
    let (a_source, b_source) = (root.join("a"), root.join("b"));
    test_grid(&a_source, true);
    test_grid(&b_source, false);
    // B: without the half of the one-loop top records
    let bank = b_source.join("qcd/qcd-1l-top.pphj");
    let file = BankFile::open(&bank).unwrap();
    let keep: Vec<_> = (0..file.len() / 2)
        .map(|i| {
            let p = &file.index[i].head.point;
            [p[0].clone(), p[1].clone(), p[2].clone()]
        })
        .collect();
    drop(file);
    let half = root.join("half.pphj");
    pp_hj::masters::release::write_subset(&BankFile::open(&bank).unwrap(), &keep, &half).unwrap();
    std::fs::rename(&half, &bank).unwrap();
    seal(&b_source);
    let (a, b) = (root.join("a.tar.zst"), root.join("b.tar.zst"));
    pack(&a_source, &a, false, 2);
    pack(&b_source, &b, false, 2);
    let grid = root.join("grid");
    install(&a, &grid, None).unwrap();
    let (records_a, digest_a) = (records(&grid), grids::grid_digest(&grid).unwrap().unwrap());
    let held = grids::grown::lock(&grid.join("grown"), true).unwrap();
    let output = root.join("out.tar.zst");
    let (packed, installed) = std::thread::scope(|scope| {
        let packer = scope.spawn(|| pack(&grid, &output, false, 2));
        std::thread::sleep(std::time::Duration::from_millis(500));
        let installer = scope.spawn(|| install(&b, &grid, None));
        std::thread::sleep(std::time::Duration::from_millis(500));
        drop(held);
        (packer.join().unwrap(), installer.join().unwrap())
    });
    assert_eq!(installed.unwrap().action, "installed");
    assert_eq!(packed.manifest.base.digest, digest_a);
    let unpacked = root.join("unpacked");
    install(&output, &unpacked, Some(&packed.sha256)).unwrap();
    assert_eq!(records(&unpacked), records_a, "the pack holds the base it names");
    assert!(grids::verify(Some(&unpacked), true).unwrap().ok);
    assert_ne!(records(&grid), records_a, "and the other base was installed after it");
    std::fs::remove_dir_all(&root).unwrap();
}

#[test]
fn a_grown_only_pack_needs_a_base_its_recipients_can_have() {
    let root = scratch("no_base");
    let source = root.join("source");
    test_grid(&source, true);
    std::fs::remove_file(source.join("SHA256SUMS")).unwrap();
    let output = root.join("overlay.tar.zst");
    let error = grids::pack(&PackOptions { directory: Some(source.clone()), grown_only: true, ..PackOptions::new(&output) })
        .unwrap_err()
        .to_string();
    assert!(error.contains("no base grid"), "{error}");
    assert!(!output.exists());
    std::fs::remove_dir_all(&root).unwrap();
}

/// A pack cancelled while it compresses stops at once (a cancelled read is not retried) and
/// leaves nothing behind.
#[test]
fn a_pack_cancelled_while_it_compresses_stops() {
    use pp_hj::progress::Monitor;
    let root = scratch("cancel_compressing");
    let source = root.join("source");
    test_grid(&source, true);
    let output = root.join("slow.tar.zst");
    let monitor = Monitor::new();
    let (sender, receiver) = std::sync::mpsc::channel();
    let watcher = monitor.clone();
    let cancelled_at = std::thread::spawn(move || {
        while watcher.snapshot().bytes_done == 0 {
            std::thread::sleep(std::time::Duration::from_millis(2));
        }
        watcher.cancel();
        std::time::Instant::now()
    });
    {
        let (source, output, monitor) = (source.clone(), output.clone(), monitor.clone());
        std::thread::spawn(move || {
            let options =
                PackOptions { directory: Some(source), level: Some(19), threads: Some(1), ..PackOptions::new(&output) };
            let _ = sender.send(monitor.run(|| grids::pack(&options)));
        });
    }
    let result = receiver.recv_timeout(std::time::Duration::from_secs(120)).expect("the cancelled pack returns");
    let returned = std::time::Instant::now();
    assert!(matches!(result, Err(pp_hj::Error::Cancelled(_))), "{result:?}");
    let delay = returned.duration_since(cancelled_at.join().unwrap());
    assert!(delay < std::time::Duration::from_secs(10), "{delay:?}");
    assert!(!output.exists());
    assert!(std::fs::read_dir(&root).unwrap().all(|e| !e.unwrap().file_name().to_string_lossy().starts_with('.')));
    std::fs::remove_dir_all(&root).unwrap();
}

/// Ctrl-C (SIGINT) stops `pp_hj grids fetch` cleanly with status 130, here during a
/// download that stalls.
#[test]
fn ctrl_c_interrupts_the_command_line() {
    use std::io::{BufRead, BufReader};
    if std::process::Command::new("curl").arg("--version").output().is_err() {
        eprintln!("no curl; skipped");
        return;
    }
    let root = scratch("sigint");
    let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let port = listener.local_addr().unwrap().port();
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            let Ok(mut stream) = stream else { continue };
            let mut reader = BufReader::new(stream.try_clone().unwrap());
            loop {
                let mut line = String::new();
                if reader.read_line(&mut line).unwrap_or(0) == 0 || line == "\r\n" {
                    break;
                }
            }
            // a large archive that sends a little, then nothing
            let _ = stream.write_all(b"HTTP/1.1 200 OK\r\nContent-Length: 100000000\r\n\r\n");
            let _ = stream.write_all(&[0u8; 4096]);
            std::thread::sleep(std::time::Duration::from_secs(300));
        }
    });
    let mut child = std::process::Command::new(env!("CARGO_BIN_EXE_pp_hj"))
        .args(["grids", "fetch", "--url", &format!("http://127.0.0.1:{port}/grid.tar.zst"), "--dir"])
        .arg(root.join("grid"))
        .env_remove("PP_HJ_CACHE_DIR")
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    std::thread::sleep(std::time::Duration::from_secs(3));
    let killed = std::process::Command::new("kill").args(["-INT", &child.id().to_string()]).status().unwrap();
    assert!(killed.success());
    let started = std::time::Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break status;
        }
        assert!(started.elapsed() < std::time::Duration::from_secs(30), "pp_hj did not stop");
        std::thread::sleep(std::time::Duration::from_millis(50));
    };
    let mut stderr = String::new();
    std::io::Read::read_to_string(&mut child.stderr.take().unwrap(), &mut stderr).unwrap();
    assert_eq!(status.code(), Some(130), "{stderr}");
    assert!(stderr.contains("interrupted"), "{stderr}");
    assert_eq!(grids::status(Some(&root.join("grid"))).unwrap().kind, "none");
    std::fs::remove_dir_all(&root).unwrap();
}
