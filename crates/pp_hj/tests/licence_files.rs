//! The Python package carries a copy of the repository's licence file, which its wheel
//! ships in `dist-info/licenses`.

#[test]
fn python_package_licence_files_equal_the_repository_files() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    for name in ["LICENSE"] {
        let original = std::fs::read(root.join(name)).expect("repository licence file");
        let copy = std::fs::read(root.join("crates/pp_hj_py").join(name)).expect("package copy");
        assert!(original == copy, "crates/pp_hj_py/{name} differs from {name}");
    }
}
