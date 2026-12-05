//! The on-disk cache of the compiled QCD coefficients: a second construction loads the
//! evaluator and gives bit-identical results. What the cache holds is known before a
//! construction (the announcement of a set-up stage says "compiling" or "reading"); the
//! record of the stage says what was done (a damaged file is compiled again), and "once on
//! this machine" is said only where a file can be stored.

use pp_hj::ew::projection::Projection;
use pp_hj::progress::{Kept, SetupKind};
use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude};

#[test]
fn compiled_coefficients_are_stored_and_loaded() {
    let dir = std::env::temp_dir().join(format!("pp_hj_qcd_cache_test_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    // SAFETY: this test binary has a single test, no other thread reads the environment.
    unsafe { std::env::set_var("PP_HJ_EVALUATOR_CACHE", &dir) };
    assert!(!CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 2) && !CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 1));
    let first = CompiledAmplitude::new(AmplitudeSet::Qqhg1, 2, 1).unwrap();
    assert_eq!(first.statistics().loaded, 0);
    let files = std::fs::read_dir(&dir).unwrap().count();
    assert_eq!(files, 4, "one file per piece (ytqcd, ytmt, ytmb, ybmt)");
    // the cache is known to hold this set now, and no other set or loop order
    assert!(CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 2));
    assert!(!CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 1) && !CompiledAmplitude::in_cache(AmplitudeSet::Qqhg2, 2));
    CompiledAmplitude::new(AmplitudeSet::Qqhg1, 1, 1).unwrap();
    assert!(CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 1));
    std::fs::read_dir(&dir).unwrap().flatten().filter(|e| e.file_name().to_string_lossy().contains("-1l-")).for_each(|e| {
        std::fs::remove_file(e.path()).unwrap();
    });
    assert!(!CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 1));
    // the process-wide set of another subprocess: its stage says "compiling" the first time
    // (and that the machine keeps it), and is in the log once
    assert!(!CompiledAmplitude::in_cache(AmplitudeSet::Qqhg2, 2));
    let stages = |what: &str| {
        pp_hj::progress::setup_log()
            .into_iter()
            .filter(|record| record.setup.kind == SetupKind::Coefficients && record.setup.subject == "q g > H q" && record.setup.done.starts_with(what))
            .collect::<Vec<_>>()
    };
    CompiledAmplitude::shared(AmplitudeSet::Qqhg2, 2).unwrap();
    CompiledAmplitude::shared(AmplitudeSet::Qqhg2, 2).unwrap();
    let compiled = stages("compiled the two-loop coefficient functions of q g > H q");
    assert_eq!(compiled.len(), 1, "{:?}", pp_hj::progress::setup_log());
    assert_eq!((compiled[0].setup.kept, compiled[0].setup.loops), (Kept::Machine, 2));
    assert!(stages("read ").is_empty());
    assert!(CompiledAmplitude::in_cache(AmplitudeSet::Qqhg2, 2));
    // the compiled projection of the electroweak engines, in the same directory
    assert!(!Projection::in_cache() && !Projection::shared_is_built());
    Projection::shared().unwrap();
    assert!(Projection::in_cache() && Projection::shared_is_built());
    let second = CompiledAmplitude::new(AmplitudeSet::Qqhg1, 2, 1).unwrap();
    assert_eq!(second.statistics().loaded, 4);
    assert_eq!(first.statistics().instructions, second.statistics().instructions);
    // a corrupted file is rebuilt, not trusted
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if !path.file_name().is_some_and(|name| name.to_string_lossy().starts_with("qcd-qqhg1-2l-")) {
            continue;
        }
        let mut bytes = std::fs::read(&path).unwrap();
        let n = bytes.len();
        bytes[n / 2] ^= 0xff;
        std::fs::write(&path, bytes).unwrap();
    }
    let third = CompiledAmplitude::new(AmplitudeSet::Qqhg1, 2, 1).unwrap();
    assert_eq!(third.statistics().loaded, 0);
    // The process-wide set finds such files and announces a read; what it then does is a
    // compilation, and its record says so.
    let damage = |prefix: &str| {
        for entry in std::fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if path.file_name().is_some_and(|name| name.to_string_lossy().starts_with(prefix)) {
                let mut bytes = std::fs::read(&path).unwrap();
                let n = bytes.len();
                bytes[n / 2] ^= 0xff;
                std::fs::write(&path, bytes).unwrap();
            }
        }
    };
    damage("qcd-qqhg1-2l-ytqcd-");
    assert!(CompiledAmplitude::in_cache(AmplitudeSet::Qqhg1, 2));
    let rebuilt = CompiledAmplitude::shared(AmplitudeSet::Qqhg1, 2).unwrap();
    assert_eq!(rebuilt.statistics().loaded, 3, "three files are read, the damaged one is compiled again");
    let of = |subject: &str, loops: u8| {
        pp_hj::progress::setup_log()
            .into_iter()
            .filter(|record| record.setup.kind == SetupKind::Coefficients && record.setup.subject == subject && record.setup.loops == loops)
            .collect::<Vec<_>>()
    };
    let records = of("q q~ > H g", 2);
    assert_eq!(records.len(), 1, "{records:?}");
    assert_eq!(records[0].setup.done, "compiled the two-loop coefficient functions of q q~ > H g");
    assert_eq!(records[0].setup.kept, Kept::Machine);
    // A cache directory that cannot be made stores nothing: every process compiles for
    // itself, and the stage says "once per process", not "once on this machine".
    let file = dir.join("a-file");
    std::fs::write(&file, b"not a directory").unwrap();
    // SAFETY: as above.
    unsafe { std::env::set_var("PP_HJ_EVALUATOR_CACHE", file.join("cache")) };
    assert!(!CompiledAmplitude::in_cache(AmplitudeSet::Gghg, 1));
    let unstored = CompiledAmplitude::shared(AmplitudeSet::Gghg, 1).unwrap();
    assert_eq!(unstored.statistics().loaded, 0);
    let records = of("g g > H g", 1);
    assert_eq!(records.len(), 1, "{records:?}");
    assert_eq!(records[0].setup.kept, Kept::Process);
    assert!(records[0].setup.announcement().contains(", once per process"), "{}", records[0].setup.announcement());
    assert!(records[0].to_string().ends_with("(once per process)"), "{}", records[0]);
    let _ = std::fs::remove_dir_all(&dir);
}
