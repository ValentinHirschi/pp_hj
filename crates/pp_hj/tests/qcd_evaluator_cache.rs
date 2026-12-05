//! The on-disk cache of the compiled QCD coefficients: a second construction loads the
//! evaluator and gives bit-identical results. What the cache holds is known before a
//! construction (the announcement of a set-up stage says "compiling" or "reading").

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
    let _ = std::fs::remove_dir_all(&dir);
}
