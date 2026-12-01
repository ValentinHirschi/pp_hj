//! Repository content: the Python package carries a copy of the repository's licence
//! file, which its wheel ships in `dist-info/licenses`; the data files hold no
//! Wolfram-language syntax.

#[test]
fn python_package_licence_equals_the_repository_licence() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let original = std::fs::read(root.join("LICENSE")).expect("repository licence file");
    let copy = std::fs::read(root.join("crates/pp_hj_py/LICENSE")).expect("package copy");
    assert!(original == copy, "crates/pp_hj_py/LICENSE differs from LICENSE");
}

/// Data files (`.txt`, `.dat`, `.json`, `.csv` under `data/`, `benchmarks/`, `example/`
/// and the test data) hold no Wolfram-language syntax: no `Head[...]` calls of the old
/// code's symbolic files, no delayed rules (CLOSEOUT-FIX2). The symbolic input of the
/// top-loop coefficient generator, `data/top_loop/FFlist_HJ1L.txt`, is four lines of plain
/// call syntax.
#[test]
fn data_files_hold_no_wolfram_language_syntax() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let heads = [
        "Sqrt[", "Log[", "PolyLog[", "List[", "Power[", "Times[", "Plus[", "Rational[", "Complex[",
        "Exp[", "Pi[", "canMI[", "vv[", "SWAPMAS[", "HPL[", "Zeta[", "Rule[", "SeriesData[",
    ];
    let mut stack: Vec<std::path::PathBuf> = ["data", "benchmarks", "example", "crates/pp_hj/tests"]
        .iter()
        .map(|d| root.join(d))
        .collect();
    let mut checked = 0;
    while let Some(path) = stack.pop() {
        if path.is_dir() {
            for entry in std::fs::read_dir(&path).unwrap() {
                stack.push(entry.unwrap().path());
            }
            continue;
        }
        let data = matches!(
            path.extension().and_then(|e| e.to_str()),
            Some("txt" | "dat" | "json" | "csv")
        );
        if !data {
            continue;
        }
        let Ok(text) = std::fs::read_to_string(&path) else { continue };
        checked += 1;
        for pattern in heads.iter().chain(&[":>"]) {
            assert!(!text.contains(pattern), "{}: Wolfram-language `{pattern}`", path.display());
        }
    }
    assert!(checked > 20, "{checked} data files");
    let list = std::fs::read_to_string(root.join("data/top_loop/FFlist_HJ1L.txt")).unwrap();
    let lines: Vec<&str> = list.lines().filter(|l| !l.trim().is_empty()).collect();
    assert_eq!(lines.len(), 4, "one form factor per line");
    for line in lines {
        assert!(
            line.chars().all(|c| c.is_ascii_alphanumeric() || " ()+-*/^,_".contains(c)),
            "only plain call syntax"
        );
        let mut words = line
            .split(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
            .filter(|w| w.starts_with(|c: char| c.is_ascii_alphabetic()));
        assert!(words.all(|w| ["canMI", "sqrt", "s", "t", "b", "ieps"].contains(&w)));
    }
}
