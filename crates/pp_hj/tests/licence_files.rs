//! The Python package carries a copy of the repository's licence file, which its wheel
//! ships in `dist-info/licenses`.

#[test]
fn python_package_licence_equals_the_repository_licence() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let original = std::fs::read(root.join("LICENSE")).expect("repository licence file");
    let copy = std::fs::read(root.join("crates/pp_hj_py/LICENSE")).expect("package copy");
    assert!(original == copy, "crates/pp_hj_py/LICENSE differs from LICENSE");
}
