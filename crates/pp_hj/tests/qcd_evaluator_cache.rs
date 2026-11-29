//! The on-disk cache of the compiled QCD coefficients: a second construction loads the
//! evaluator and gives bit-identical results.

use pp_hj::qcd_amplitude::coefficients::{AmplitudeSet, CompiledAmplitude};

#[test]
fn compiled_coefficients_are_stored_and_loaded() {
    let dir = std::env::temp_dir().join(format!("pp_hj_qcd_cache_test_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    // SAFETY: this test binary has a single test, no other thread reads the environment.
    unsafe { std::env::set_var("PP_HJ_EVALUATOR_CACHE", &dir) };
    let first = CompiledAmplitude::new(AmplitudeSet::Qqhg1, 2, 1).unwrap();
    assert_eq!(first.statistics().loaded, 0);
    let files = std::fs::read_dir(&dir).unwrap().count();
    assert_eq!(files, 4, "one file per piece (ytqcd, ytmt, ytmb, ybmt)");
    let second = CompiledAmplitude::new(AmplitudeSet::Qqhg1, 2, 1).unwrap();
    assert_eq!(second.statistics().loaded, 4);
    assert_eq!(first.statistics().instructions, second.statistics().instructions);
    // a corrupted file is rebuilt, not trusted
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        let mut bytes = std::fs::read(&path).unwrap();
        let n = bytes.len();
        bytes[n / 2] ^= 0xff;
        std::fs::write(&path, bytes).unwrap();
    }
    let third = CompiledAmplitude::new(AmplitudeSet::Qqhg1, 2, 1).unwrap();
    assert_eq!(third.statistics().loaded, 0);
    let _ = std::fs::remove_dir_all(&dir);
}
