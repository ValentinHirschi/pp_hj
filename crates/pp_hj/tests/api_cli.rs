//! The `pp_hj` command-line tool, run as a process: the old MadGraph check layout and
//! numbers, batch evaluation from JSON and CSV, form factors in the old scripts' layout,
//! parameter cards, input validation, error exits, and the command-line examples of
//! DOCUMENTATION.md run as written.
//!
//! Without a Symbolica licence only one process per user may use Symbolica at a time, so
//! the `pp_hj` processes of these tests then run one after the other (this test process
//! itself never uses Symbolica). Run unlicensed with a private `SYMBOLICA_LOCK_DIR` when
//! other Symbolica programs of the same user may be running.

use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::{Mutex, MutexGuard, OnceLock, PoisonError};

use serde_json::Value;

const BINARY: &str = env!("CARGO_BIN_EXE_pp_hj");

/// Whether the `pp_hj` binary runs with a Symbolica licence (asked once; `pp_hj licence`
/// does not use Symbolica's restricted state).
fn licensed() -> bool {
    static LICENSED: OnceLock<bool> = OnceLock::new();
    *LICENSED.get_or_init(|| {
        let output = Command::new(BINARY)
            .arg("licence")
            .output()
            .expect("the pp_hj binary runs");
        String::from_utf8_lossy(&output.stdout).starts_with("licensed: true")
    })
}

/// Held while a `pp_hj` process runs when Symbolica is not licensed.
fn exclusive() -> Option<MutexGuard<'static, ()>> {
    static SERIAL: Mutex<()> = Mutex::new(());
    (!licensed()).then(|| SERIAL.lock().unwrap_or_else(PoisonError::into_inner))
}

fn run(arguments: &[&str]) -> Output {
    let _turn = exclusive();
    Command::new(BINARY)
        .args(arguments)
        .output()
        .expect("the pp_hj binary runs")
}

/// Exit status 1 with `pp_hj: error:` and `expected` on standard error.
fn fails_with(arguments: &[&str], expected: &str) {
    let output = run(arguments);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{arguments:?}: {stderr}");
    assert!(
        stderr.contains("pp_hj: error:") && stderr.contains(expected),
        "{arguments:?}: expected '{expected}' in\n{stderr}"
    );
    assert!(
        !stderr.contains("panicked"),
        "{arguments:?} panicked:\n{stderr}"
    );
}

fn stdout(output: &Output) -> String {
    assert!(
        output.status.success(),
        "pp_hj failed ({:?}):\n{}\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout.clone()).unwrap()
}

/// The table of `qcd-check` with transports switched off (`--qcd-region nodes`): the
/// one-loop rows are computed, the four two-loop rows cannot be, so the command prints the
/// whole table and exits with status 1.
fn qcd_check_without_transports(arguments: &[&str]) -> String {
    let output = run(arguments);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{arguments:?}: {stderr}");
    assert!(
        stderr.contains("4 of the 8 validation rows could not be computed"),
        "{arguments:?}: {stderr}"
    );
    String::from_utf8(output.stdout).unwrap()
}

fn scratch(name: &str) -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("pp_hj_api_cli_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    directory
}

/// The value at the end of a ` n) Matrix element for (...) = value` line with `label`.
fn matrix_element(text: &str, label: &str) -> f64 {
    let line = text
        .lines()
        .find(|line| line.contains(&format!("({label}) =")))
        .unwrap_or_else(|| panic!("no line for {label} in\n{text}"));
    line.rsplit('=')
        .next()
        .unwrap()
        .trim()
        .replace("E", "e")
        .parse()
        .unwrap()
}

fn relative(value: f64, reference: f64) -> f64 {
    (value / reference - 1.0).abs()
}

/// The inputs of the old plugin's `param_card.dat`, with which the old numbers were
/// produced: the masses of `--electroweak-reference` (`MH = 125.09`, `MT = ymt = 173`)
/// and `aEWM1` truncated to `132.2319` (the other inputs are the defaults).
const OLD_CARD: [&str; 3] = ["--electroweak-reference", "--aEWM1", "132.2319"];

/// Largest relative change of an electroweak quantity at the check point between the old
/// code's evaluation (at its grid's mass ratio) and the card's masses (about `1.7e-7`).
const GRID_RATIO_SHIFT: f64 = 1e-6;

#[test]
fn check_reproduces_the_old_standalone_output() {
    let text = stdout(&run(&[
        "check",
        "--precision",
        "1e-12",
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
    ]));
    println!("{text}");
    // The momentum table of the old output, digit for digit.
    for line in [
        " -----------------------------",
        " n   E   px   py   pz   m ",
        " 1   0.5000000E+03  0.0000000E+00  0.0000000E+00  0.5000000E+03  0.0000000E+00",
        " 2   0.5000000E+03  0.0000000E+00  0.0000000E+00 -0.5000000E+03  0.0000000E+00",
        " 3   0.5078238E+03  0.1091886E+03  0.4378703E+03 -0.1964304E+03  0.1250900E+03",
        " 4   0.4921762E+03 -0.1091886E+03 -0.4378703E+03  0.1964304E+03  0.1078959E-04",
        " Selected squared coupling orders combination for the sum below:",
    ] {
        assert!(text.lines().any(|l| l == line), "missing line '{line}'");
    }
    // The three entries and the total against the old numbers (the electroweak ones
    // within the old code's shift of the mass ratio, HEFT to 1e-12), and the old prefix
    // of every line (HEFT up to the first 15 significant digits).
    let entries = [
        (
            "QCD=6 GGGHEW=2 GGGHEFT=0",
            5.8687340870758073e-8,
            GRID_RATIO_SHIFT,
            " 1) Matrix element for (QCD=6 GGGHEW=2 GGGHEFT=0) =    5.86873",
        ),
        (
            "QCD=6 GGGHEW=1 GGGHEFT=1",
            2.1698252286841051e-5,
            GRID_RATIO_SHIFT,
            " 2) Matrix element for (QCD=6 GGGHEW=1 GGGHEFT=1) =    2.16982",
        ),
        (
            "QCD=6 GGGHEW=0 GGGHEFT=2",
            2.1754014903880943e-3,
            1e-12,
            " 3) Matrix element for (QCD=6 GGGHEW=0 GGGHEFT=2) =    2.17540149038809",
        ),
    ];
    for (label, reference, allowed, prefix) in entries {
        let value = matrix_element(&text, label);
        println!("{label}: deviation {:.2e}", relative(value, reference));
        assert!(relative(value, reference) < allowed, "{label}");
        assert!(text.lines().any(|l| l.starts_with(prefix)), "{prefix}");
    }
    let total = text
        .lines()
        .find(|l| l.starts_with(" Total Matrix element = "))
        .unwrap();
    assert!(total.ends_with("  GeV^           0"), "{total}");
    let value: f64 = total
        .trim_start_matches(" Total Matrix element = ")
        .split_whitespace()
        .next()
        .unwrap()
        .replace('E', "e")
        .parse()
        .unwrap();
    assert!(relative(value, 2.1698252286841051e-5) < GRID_RATIO_SHIFT);
    assert_eq!(value, matrix_element(&text, "QCD=6 GGGHEW=1 GGGHEFT=1"));
}

#[test]
fn check_of_the_top_loop_and_per_helicity() {
    let text = stdout(&run(&[
        "check",
        "--electroweak-reference",
        "--precision",
        "1e-12",
        "--process",
        "generate g g > H g GGGHQCD^2==2",
    ]));
    assert!(relative(matrix_element(&text, "GGGHQCD=2"), 1.1756452683972119e-3) < 1e-12);
    assert!(text.contains(" 1) Matrix element for (GGGHQCD=2) =    1.17564526839721"));
    // Eight configurations and their sum.
    let all = stdout(&run(&[
        "check",
        "--electroweak-reference",
        "--precision",
        "1e-12",
        "--process",
        "GGGHQCD^2==2",
        "--helicity",
        "all",
    ]));
    assert_eq!(all.matches("Helicity configuration").count(), 8);
    let sum_line = all
        .lines()
        .skip_while(|l| !l.contains("Sum over the eight"))
        .nth(1)
        .unwrap();
    let sum: f64 = sum_line
        .rsplit('=')
        .next()
        .unwrap()
        .trim()
        .replace('E', "e")
        .parse()
        .unwrap();
    assert!(relative(sum, 1.1756452683972119e-3) < 1e-12);
    let one = stdout(&run(&[
        "check",
        "--process",
        "GGGHQCD^2==2",
        "--helicity",
        "+-+",
    ]));
    assert!(one.contains("Helicity configuration +-+ (index 5"));
}

#[test]
fn check_of_the_gg_to_h_processes() {
    let cases = [
        (
            "g g > H GGHEFT^2==2 QCD^2==4",
            "QCD=4 GGHEFT=2",
            9.8921556514387915e-3,
        ),
        (
            "g g > H GGHEFT^2==2 QCD^2==6",
            "QCD=6 GGHEFT=2",
            7.5442032032723176e-3,
        ),
        (
            "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==4",
            "QCD=4 GGHEW=1 GGHEFT=1",
            5.1508192663885107e-4,
        ),
        (
            "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6",
            "QCD=6 GGHEW=1 GGHEFT=1",
            3.6824078313995917e-4,
        ),
    ];
    for (process, label, reference) in cases {
        let text = stdout(&run(&[
            "check",
            OLD_CARD[0],
            OLD_CARD[1],
            OLD_CARD[2],
            "--process",
            process,
        ]));
        assert!(
            relative(matrix_element(&text, label), reference) < 1e-12,
            "{process}"
        );
        assert!(text.contains("GeV^           2"));
        assert!(text.contains(
            " 3   0.1250900E+03  0.0000000E+00  0.0000000E+00  0.0000000E+00  0.1250900E+03"
        ));
    }
}

fn write(path: &Path, text: &str) {
    std::fs::write(path, text).unwrap();
}

#[test]
fn eval_reads_json_and_csv_and_writes_both() {
    let directory = scratch("eval");
    // JSON momenta (the check point, once as 16 numbers and once as four-vectors), with
    // per-point alpha_s and mu_r.
    // MadGraph's check point (RAMBO reproduced exactly by the library).
    let p = pp_hj::calculator::madgraph::check_point(125.09)
        .momenta
        .concat();
    let vectors: Vec<Vec<f64>> = p.chunks(4).map(<[f64]>::to_vec).collect();
    let input = serde_json::json!({
        "momenta": [p.to_vec(), vectors],
        "alpha_s": [0.118, 0.236],
        "mu_r": [125.09, 62.5],
    });
    let json_in = directory.join("points.json");
    write(&json_in, &input.to_string());
    let json_out = directory.join("values.json");
    stdout(&run(&[
        "eval",
        json_in.to_str().unwrap(),
        "--term",
        "heft2",
        "--term",
        "GGGHQCD^2==2",
        "--term",
        "2Re(top HEFT*)",
        "--output",
        json_out.to_str().unwrap(),
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
    ]));
    let document: Value =
        serde_json::from_str(&std::fs::read_to_string(&json_out).unwrap()).unwrap();
    assert_eq!(document["points"], 2);
    // The inputs used are echoed.
    assert_eq!(document["inputs"]["MH"], 125.09);
    assert_eq!(document["inputs"]["MT"], 173.0);
    assert_eq!(document["inputs"]["aEWM1"], 132.2319);
    assert_eq!(document["inputs"]["MB"], 4.2);
    // a per-point scale is not one input: the echo leaves it out (the output has the column)
    assert!(document["inputs"]["qcd"].get("mu_r").is_none(), "{}", document["inputs"]);
    assert_eq!(document["process"], "g g > H g");
    let terms = document["terms"].as_array().unwrap();
    assert_eq!(terms[1]["name"], "|top|^2");
    assert_eq!(terms[1]["key"], "top2");
    assert_eq!(terms[1]["orders"], "GGGHQCD^2==2");
    for term in terms {
        let values = term["values"].as_array().unwrap();
        // The three terms scale as aS^3: doubling aS multiplies by 8.
        let ratio = values[1].as_f64().unwrap() / values[0].as_f64().unwrap();
        assert!((ratio / 8.0 - 1.0).abs() < 1e-12, "{term}");
        assert!(term["met"].as_array().unwrap().iter().all(|m| m == true));
        assert!(term["errors"][0].as_f64().unwrap() >= 0.0);
    }
    assert_eq!(document["mu_r"][1], 62.5);
    let heft = terms[0]["values"][0].as_f64().unwrap();
    assert!(relative(heft, 2.1754014903880943e-3) < 1e-12);
    let top = terms[1]["values"][0].as_f64().unwrap();
    assert!(relative(top, 1.1756452683972119e-3) < 1e-12);

    // CSV invariants with explicit u, written as CSV.
    let mh2 = 125.09_f64 * 125.09;
    let csv_in = directory.join("points.csv");
    let u0 = mh2 - 1.0e6 + 2.957_458_221_065_934_05e5;
    write(
        &csv_in,
        &format!(
            "s,t,u\n1.0e6,-2.95745822106593405e5,{u0:e}\n4.0e5,-1.0e5,{:e}\n",
            mh2 - 3.0e5
        ),
    );
    let csv_out = directory.join("values.csv");
    stdout(&run(&[
        "eval",
        csv_in.to_str().unwrap(),
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
        "--term",
        "heft2",
        "--term",
        "top2",
        "--output",
        csv_out.to_str().unwrap(),
    ]));
    let text = std::fs::read_to_string(&csv_out).unwrap();
    let mut lines = text.lines();
    // The inputs as a comment line before the header.
    let comment = lines.next().unwrap();
    assert!(comment.starts_with("# pp_hj g g > H g inputs: ") && comment.contains("MH=125.09"), "{comment}");
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    assert_eq!(
        header,
        [
            "index",
            "heft2",
            "heft2_error",
            "heft2_met",
            "top2",
            "top2_error",
            "top2_met",
            "met",
            "failure"
        ]
    );
    let first: Vec<&str> = lines.next().unwrap().split(',').collect();
    assert!(relative(first[1].parse().unwrap(), 2.1754014903880943e-3) < 1e-12);
    assert!(relative(first[4].parse().unwrap(), 1.1756452683972119e-3) < 1e-12);
    assert_eq!(first[7], "true");
    assert_eq!(lines.count(), 1);

    // Standard input and CSV output on standard output, one helicity configuration.
    let turn = exclusive();
    let mut child = Command::new(BINARY)
        .args([
            "eval",
            "-",
            "--input-format",
            "csv",
            "--format",
            "csv",
            "--term",
            "heft2",
            "--helicity",
            "7",
        ])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    use std::io::Write;
    child
        .stdin
        .take()
        .unwrap()
        .write_all(b"s,t\n1.0e6,-2.95745822106593405e5\n")
        .unwrap();
    let output = child.wait_with_output().unwrap();
    drop(turn);
    let text = stdout(&output);
    let mut lines = text.lines();
    let comment = lines.next().unwrap();
    assert!(
        comment.starts_with("# pp_hj g g > H g inputs: ")
            && comment.contains(" MH=125.0 ")
            && comment.contains(" MT=173.05466381079322 ")
            && comment.contains(" MB=4.2 "),
        "{text}"
    );
    assert!(lines.next().unwrap().starts_with("index,heft2,heft2_error,heft2_met,met,failure"));
    std::fs::remove_dir_all(&directory).unwrap();
}

/// The W form factors at the check point with the old card, in the old scripts' layout:
/// within the old code's shift of the mass ratio of the old numbers (the old code
/// evaluated at its grid's mass ratio, here the card's masses are used).
#[test]
fn form_factors_in_the_old_script_layout() {
    let output = stdout(&run(&[
        "form-factors",
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
        "--s",
        "1.00000000000000000e+06",
        "--t",
        "-2.95745822106593405e+05",
        "--contribution",
        "w",
        "--old-layout",
        "--tolerance",
        "1e-13",
    ]));
    let lines: Vec<&str> = output.lines().collect();
    assert_eq!(lines.first(), Some(&"START_OUTPUT_STREAM"));
    assert_eq!(lines.last(), Some(&"END_OUTPUT_STREAM"));
    let values: Vec<f64> = lines[1..9].iter().map(|l| l.parse().unwrap()).collect();
    let old: [f64; 8] = [
        1.4975814776786e-14,
        8.165537650467662e-15,
        -2.0295037707602994e-14,
        2.337502335716104e-14,
        -6.85770425950888e-14,
        -1.6960500322174485e-14,
        1.1779994961757748e-14,
        -7.28554176367769e-14,
    ];
    let scale = old.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let mut largest: f64 = 0.0;
    for (value, reference) in values.iter().zip(old) {
        largest = largest.max((value - reference).abs() / scale);
    }
    println!("largest deviation from the old numbers: {largest:.2e} of the largest");
    assert!(largest > 1e-10 && largest < GRID_RATIO_SHIFT, "{largest}");
    // JSON with every contribution.
    let json = stdout(&run(&[
        "form-factors",
        "--s",
        "4e5",
        "--t",
        "-1e5",
        "--contribution",
        "top",
        "--json",
    ]));
    let document: Value = serde_json::from_str(&json).unwrap();
    assert_eq!(document["form_factors"][0]["contribution"], "TopLoop");
    let mut keys: Vec<&String> = document["form_factors"][0]
        .as_object()
        .unwrap()
        .keys()
        .collect();
    keys.sort();
    assert_eq!(
        keys,
        ["contribution", "im", "re", "relative_error", "tolerance"]
    );
    assert_eq!(
        document["form_factors"][0]["re"].as_array().unwrap().len(),
        4
    );
}

#[test]
fn a_param_card_sets_the_inputs() {
    let directory = scratch("card");
    let card = directory.join("param_card.dat");
    write(
        &card,
        "Block SMINPUTS\n    1 1.322319e+02 # aEWM1\n    2 1.166390e-05 # Gf\n    3 1.180000e-01 # aS\nBlock MASS\n    6 1.730000e+02 # MT\n   23 9.118760e+01 # MZ\n   25 1.250900e+02 # MH\nBlock YUKAWA\n    6 1.730000e+02 # ymt\n",
    );
    let text = stdout(&run(&[
        "check",
        "--param-card",
        card.to_str().unwrap(),
        "--process",
        "GGGHQCD^2==2",
        "--precision",
        "1e-12",
    ]));
    assert!(relative(matrix_element(&text, "GGGHQCD=2"), 1.1756452683972119e-3) < 1e-12);
    // Changing the top mass on the command line changes the result.
    let heavier = stdout(&run(&[
        "check",
        "--param-card",
        card.to_str().unwrap(),
        "--MT",
        "180",
        "--process",
        "GGGHQCD^2==2",
    ]));
    assert!(relative(matrix_element(&heavier, "GGGHQCD=2"), 1.1756452683972119e-3) > 1e-3);
    // MB = 0 and ymb = 0 in a card are accepted: the electroweak and top-loop values do
    // not change, the bottom loop vanishes.
    let massless = directory.join("massless.dat");
    write(
        &massless,
        &format!(
            "{}Block MASS\n    5 0.000000e+00 # MB\nBlock YUKAWA\n    5 0.0 # ymb\n",
            std::fs::read_to_string(&card).unwrap()
        ),
    );
    let text = stdout(&run(&[
        "check",
        "--param-card",
        massless.to_str().unwrap(),
        "--process",
        "GGGHQCD^2==2",
        "--precision",
        "1e-12",
    ]));
    assert!(relative(matrix_element(&text, "GGGHQCD=2"), 1.1756452683972119e-3) < 1e-12);
    let points = directory.join("points.json");
    write(&points, r#"{"s": [1.0e6], "t": [-3.0e5]}"#);
    let output: Value = serde_json::from_str(&stdout(&run(&[
        "eval",
        points.to_str().unwrap(),
        "--param-card",
        massless.to_str().unwrap(),
        "--process",
        "d g > h d",
        "--term",
        "|bottom|^2",
    ])))
    .unwrap();
    assert_eq!(output["terms"][0]["values"][0], 0.0);
    assert_eq!(output["inputs"]["MB"], 0.0);
    // The card's MU_R (Block LOOP) and PPHJ_nf (Block PPHJ) are the QCD defaults.
    let scaled = directory.join("scaled.dat");
    write(
        &scaled,
        &format!(
            "{}Block LOOP\n    1 2.500000e+02 # MU_R\nBlock PPHJ\n  10010 4.00000033e+00 # PPHJ_nf\n",
            std::fs::read_to_string(&card).unwrap()
        ),
    );
    let at = |extra: &[&str]| -> Value {
        let mut arguments = vec!["--qcd-output", "orders:1,0", "eval", points.to_str().unwrap(), "--process", "d d~ > h g", "--term", "top2"];
        arguments.extend_from_slice(extra);
        serde_json::from_str(&stdout(&run(&arguments))).unwrap()
    };
    let from_card = at(&["--param-card", scaled.to_str().unwrap()]);
    assert_eq!(from_card["inputs"]["qcd"]["mu_r"], 250.0);
    assert_eq!(from_card["inputs"]["qcd"]["nf"], 4);
    let explicit = at(&["--param-card", card.to_str().unwrap(), "--qcd-mu-r", "250"]);
    assert_eq!(from_card["terms"][0]["values"], explicit["terms"][0]["values"]);
    let default_scale = at(&["--param-card", card.to_str().unwrap()]);
    assert_ne!(from_card["terms"][0]["values"], default_scale["terms"][0]["values"]);
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn listing_commands_and_error_exits() {
    let terms = stdout(&run(&["terms"]));
    assert!(terms.contains("2Re(EW HEFT*)        ew_heft        GGGHEW^2==1 GGGHEFT^2==1"));
    let licence = stdout(&run(&["licence"]));
    assert!(licence.starts_with("licensed: "));
    // the licence of the code and of the QCD data (0BSD), with the courtesy citations
    assert!(licence.contains("code: 0BSD (LICENSE)"), "{licence}");
    let data = licence.lines().find(|line| line.starts_with("grid and QCD data")).expect("the grid and QCD data line");
    assert!(data.ends_with(pp_hj::masters::release::LICENCE), "{data}");
    assert!(data.contains("): 0BSD"), "{data}");
    for needle in ["pp_hj-grids-v1", "grids-v1", "doi:10.14428/DVN/046TAO", "V. Hirschi", "arXiv:2206.10490"] {
        assert!(data.contains(needle), "{needle}: {data}");
    }
    for absent in ["to be confirmed", "LICENSE-DATA"] {
        assert!(!licence.contains(absent), "{absent}: {licence}");
    }
    let failures = [
        vec!["eval", "/nonexistent/points.json", "--term", "heft2"],
        vec!["check", "--process", "g g > H g g GGGHEW^2==2"],
        vec!["check", "--process", "GGGHFOO^2==2"],
        vec!["check", "--process", "GGGHQCD^2==2", "--helicity", "++"],
        vec![
            "form-factors",
            "--s",
            "1e6",
            "--t",
            "1e5",
            "--contribution",
            "heft",
        ],
    ];
    for arguments in failures {
        let output = run(&arguments);
        assert_eq!(output.status.code(), Some(1), "{arguments:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(stderr.contains("pp_hj: error:"), "{arguments:?}: {stderr}");
    }
    let directory = scratch("errors");
    let bad = directory.join("bad.json");
    write(&bad, "{\"s\": [1e6], \"t\": [-1e5], \"mu_r\": [125.0]}");
    let output = run(&["eval", bad.to_str().unwrap(), "--term", "heft2"]);
    assert_eq!(output.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&output.stderr).contains("alpha_s"));
    let unknown = run(&["eval", bad.to_str().unwrap(), "--term", "|charm|^2"]);
    assert_eq!(unknown.status.code(), Some(1));
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn gg_to_h_at_the_default_masses_with_the_card_and_helicities() {
    // Pure HEFT at the default MH = 125, which the electroweak constants do not allow:
    // only the selected amplitudes are evaluated (closeout review S1).
    for (process, label, reference) in [
        ("g g > H GGHEFT^2==2 QCD^2==4", "QCD=4 GGHEFT=2", 9.863717450345926e-3),
        ("g g > H GGHEFT^2==2 QCD^2==6", "QCD=6 GGHEFT=2", 7.522514950949994e-3),
    ] {
        let text = stdout(&run(&["check", "--process", process]));
        assert!(relative(matrix_element(&text, label), reference) < 1e-15, "{process}\n{text}");
        assert!(text.contains("Estimated error of the total = ") && text.contains(" met)"), "{text}");
    }
    fails_with(
        &["check", "--process", "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==4"],
        "electroweak g g -> H constants exist only",
    );
    // Explicit --eps-order and --ew-loops win over the card's eps_order_HEFT and n_loops_EW
    // (closeout review S2); the card's values win over the defaults.
    let directory = scratch("ggh_card");
    let card_with = |loops: &str, order: &str| -> PathBuf {
        let path = directory.join(format!("card_{loops}_{order}.dat"));
        write(
            &path,
            &format!(
                "Block SMINPUTS\n    1 1.322319e+02 # aEWM1\n    2 1.166390e-05 # Gf\n    3 1.180000e-01 # aS\nBlock MASS\n    6 1.730000e+02 # MT\n   23 9.118760e+01 # MZ\n   25 1.250900e+02 # MH\nBlock YUKAWA\n    6 1.730000e+02 # ymt\nBlock GGHEW\n  22011 {loops} # n_loops_EW\nBlock GGHHEFT\n  19999 {order} # eps_order_HEFT\n"
            ),
        );
        path
    };
    let virtual_ew = "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6";
    let label = "QCD=6 GGHEW=1 GGHEFT=1";
    let value = |arguments: &[&str]| matrix_element(&stdout(&run(arguments)), label);
    let plain = |extra: &[&str]| {
        let mut arguments = vec!["check", OLD_CARD[0], OLD_CARD[1], OLD_CARD[2], "--process", virtual_ew];
        arguments.extend_from_slice(extra);
        value(&arguments)
    };
    let (all, two, three) = (plain(&[]), plain(&["--ew-loops", "2"]), plain(&["--ew-loops", "3"]));
    assert!(relative(all, 3.6824078313995917e-4) < 1e-12 && relative(two + three, all) < 1e-14);
    let card = card_with("9.900000e+01", "0.000000e+00");
    let card = card.to_str().unwrap();
    let with_card = |extra: &[&str]| {
        let mut arguments = vec!["--param-card", card, "check", "--process", virtual_ew];
        arguments.extend_from_slice(extra);
        value(&arguments)
    };
    assert_eq!(with_card(&[]), all);
    assert_eq!(with_card(&["--ew-loops", "2"]), two);
    assert_eq!(with_card(&["--ew-loops", "3"]), three);
    let two_loop_card = card_with("2.000000e+00", "0.000000e+00");
    let two_loop_card = two_loop_card.to_str().unwrap();
    let from_card = |extra: &[&str]| {
        let mut arguments = vec!["--param-card", two_loop_card, "check", "--process", virtual_ew];
        arguments.extend_from_slice(extra);
        value(&arguments)
    };
    assert_eq!(from_card(&[]), two);
    assert_eq!(from_card(&["--ew-loops", "99"]), all);
    let heft_virtual = |arguments: &[&str]| matrix_element(&stdout(&run(arguments)), "QCD=6 GGHEFT=2");
    assert_eq!(
        heft_virtual(&["--param-card", card, "check", "--process", "g g > H GGHEFT^2==2 QCD^2==6", "--eps-order", "-1"]),
        0.0
    );
    let pole_card = card_with("9.900000e+01", "-1.000000e+00");
    let pole_card = pole_card.to_str().unwrap();
    assert_eq!(heft_virtual(&["--param-card", pole_card, "check", "--process", "g g > H GGHEFT^2==2 QCD^2==6"]), 0.0);
    assert!(
        heft_virtual(&["--param-card", pole_card, "check", "--process", "g g > H GGHEFT^2==2 QCD^2==6", "--eps-order", "0"]) > 0.0
    );
    // The two gluon helicity configurations of the scalar carry half of the sum each.
    let text = stdout(&run(&["check", "--process", "g g > H GGHEFT^2==2 QCD^2==4", "--helicity", "all"]));
    assert!(text.contains(" Helicity configuration ++ (index 3, l1 l2 = 1 1)"), "{text}");
    assert!(text.contains(" Sum over the four helicity configurations:"), "{text}");
    let summed = 9.863717450345926e-3;
    let plus = matrix_element(&stdout(&run(&["check", "--process", "g g > H GGHEFT^2==2 QCD^2==4", "--helicity", "++"])), "QCD=4 GGHEFT=2");
    let mixed = matrix_element(&stdout(&run(&["check", "--process", "g g > H GGHEFT^2==2 QCD^2==4", "--helicity", "1"])), "QCD=4 GGHEFT=2");
    assert!(relative(2.0 * plus, summed) < 1e-15 && mixed == 0.0, "{plus} {mixed}");
    fails_with(&["check", "--process", "g g > H GGHEFT^2==2 QCD^2==4", "--helicity", "+-+"], "g g > H helicity");
    fails_with(&["check", "--process", "g g > H GGHEFT^2==2 QCD^2==4", "--point", "1"], "--point applies to g g > H g only");
    // A target below the rounding of the closed forms is reported as missed.
    let strict = run(&["--precision", "1e-30", "check", "--process", "g g > H GGHEFT^2==2 QCD^2==4"]);
    assert!(stdout(&strict).contains("precision target 1e-30 missed"));
    assert!(String::from_utf8_lossy(&strict.stderr).contains("was not met"));
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn qcd_terms_orders_u_and_failed_validation_rows() {
    let directory = scratch("qcd_terms");
    let points = directory.join("points.json");
    write(&points, r#"{"s": [998001.0], "t": [-282783.94857142857]}"#);
    let points = points.to_str().unwrap();
    // Unsatisfiable or contradicting plugin orders and repeated amplitudes are refused
    // (closeout review A).
    fails_with(&["eval", points, "--term", "GGHG1LQCD^2==2 PPHJ^2==0"], "selects no QCD term");
    fails_with(&["eval", points, "--term", "GGHG1LQCD^2==2 GGHG1LQCD^2==1"], "contradicting");
    fails_with(&["eval", points, "--term", "|qcd1l+bottom|^2"], "more than once");
    // W and Z with two-loop QCD pieces: not available as an interference, separate calls
    // for separate terms (closeout review S4).
    fails_with(&["eval", points, "--term", "2Re(W ytqcd*)"], "not available");
    fails_with(&["eval", points, "--term", "2Re(W HEFT*)", "--term", "2Re(ytqcd top*)"], "separate calls");
    // qcd-form-factors takes u, as eval and form-factors do (closeout review S8).
    let form_factors = |extra: &[&str]| -> Value {
        let mut arguments = vec!["qcd-form-factors", "--s", "1e6", "--t", "-2.9575e5", "--contribution", "top"];
        arguments.extend_from_slice(extra);
        serde_json::from_str(&stdout(&run(&arguments))).unwrap()
    };
    let inferred = form_factors(&[]);
    let given = form_factors(&["--u", "-688625"]);
    assert_eq!(given["u"], -688625.0);
    assert_eq!(given["form_factors"], inferred["form_factors"]);
    // Both form-factor commands print the u they evaluated (close-out confirmation): next
    // to u = 0 the completion of s and t from the exact MH^2 is not the binary64
    // MH^2 - s - t (-1 here), and replaying the printed point gives the same numbers.
    let json = |arguments: &[&str]| -> Value { serde_json::from_str(&stdout(&run(arguments))).unwrap() };
    let completed = -0.999_999_999_977_275_729_179_382_324_218_75;
    let qcd = ["qcd-form-factors", "--electroweak-reference", "--contribution", "heft", "--s", "1000000", "--t", "-984351.4919"];
    let inferred = json(&qcd);
    assert_eq!(inferred["u"], completed);
    let printed = format!("{:?}", inferred["u"].as_f64().unwrap());
    let replayed = json(&[&qcd[..], &["--u", &printed]].concat());
    assert_eq!(replayed["u"], inferred["u"]);
    assert_eq!(replayed["form_factors"], inferred["form_factors"]);
    let generic = ["form-factors", "--electroweak-reference", "--contribution", "heft", "--s", "1000000", "--t", "-984351.4919", "--json"];
    let inferred = json(&generic);
    assert_eq!(inferred["point"]["u"], completed);
    let replayed = json(&[&generic[..], &["--u", &printed]].concat());
    assert_eq!(replayed["point"], inferred["point"]);
    assert_eq!(replayed["form_factors"], inferred["form_factors"]);
    // qcd-check prints its whole table and fails when a row could not be computed
    // (closeout review C): two-loop rows need transports, which --qcd-region nodes forbids.
    let output = run(&["--qcd-region", "nodes", "qcd-check"]);
    let table = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{table}\n{stderr}");
    assert!(table.contains("P50 g g > h g") && table.contains("P40 g d > h d"), "{table}");
    assert!(stderr.contains("4 of the 8 validation rows could not be computed: P10 g g > h g, P20"), "{stderr}");
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn eval_rejects_malformed_input_before_evaluating() {
    let directory = scratch("malformed");
    let file = |name: &str, text: &str| {
        let path = directory.join(name);
        write(&path, text);
        path.to_str().unwrap().to_string()
    };
    // A mu_r or alpha_s column whose length differs from the number of points, with CSV
    // and with JSON output (the CSV writer used to index past the end).
    let mu_short = file(
        "mu_short.json",
        "{\"s\": [1e6, 4e5], \"t\": [-2.95745822106593405e5, -1e5], \"alpha_s\": [0.118, 0.13], \"mu_r\": [125.0]}",
    );
    for format in ["csv", "json"] {
        fails_with(
            &["eval", &mu_short, "--term", "heft2", "--format", format],
            "mu_r has 1 values for 2 points",
        );
    }
    let alpha_long = file(
        "alpha_long.json",
        "{\"s\": [1e6], \"t\": [-1e5], \"alpha_s\": [0.118, 0.13]}",
    );
    fails_with(
        &["eval", &alpha_long, "--term", "heft2"],
        "alpha_s has 2 values for 1 points",
    );
    // No points.
    let empty = file("empty.json", "{\"s\": [], \"t\": []}");
    fails_with(&["eval", &empty, "--term", "heft2"], "no points");
    let no_momenta = file("no_momenta.json", "{\"momenta\": []}");
    fails_with(&["eval", &no_momenta, "--term", "heft2"], "no points");
    let header_only = file("header_only.csv", "s,t\n");
    fails_with(&["eval", &header_only, "--term", "heft2"], "no data rows");
    // JSON read as CSV: the header is not a list of column names.
    let json = file(
        "momenta.json",
        "{\"momenta\": [[500,0,0,500,500,0,0,-500,600,0,0,0,400,0,0,0]]}",
    );
    fails_with(
        &["eval", &json, "--input-format", "csv", "--term", "heft2"],
        "is not a column name",
    );
    let duplicate = file("duplicate.csv", "s,t,s\n1e6,-1e5,1e6\n");
    fails_with(&["eval", &duplicate, "--term", "heft2"], "twice");
    // Momentum columns: exactly 16 (plus the reserved ones).
    let p = pp_hj::calculator::madgraph::check_point(125.09)
        .momenta
        .concat();
    let row: Vec<String> = p.iter().map(|x| format!("{x:e}")).collect();
    let names: Vec<String> = (0..16)
        .map(|i| format!("p{}_{}", i / 4 + 1, i % 4))
        .collect();
    let good = file(
        "momenta16.csv",
        &format!(
            "id,{},alpha_s\n7,{},0.118\n",
            names.join(","),
            row.join(",")
        ),
    );
    let text = stdout(&run(&[
        "eval",
        &good,
        "--term",
        "heft2",
        "--format",
        "csv",
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
    ]));
    // The inputs comment, the header, then the rows.
    let values: Vec<&str> = text.lines().nth(2).unwrap().split(',').collect();
    assert!(relative(values[2].parse().unwrap(), 2.1754014903880943e-3) < 1e-12);
    let extra = file(
        "momenta17.csv",
        &format!("{},extra\n{},1\n", names.join(","), row.join(",")),
    );
    fails_with(
        &["eval", &extra, "--term", "heft2"],
        "16 momentum columns (found 17",
    );
    // Other columns next to s and t are ignored with a notice.
    let weights = file(
        "weights.csv",
        "s,t,weight\n1e6,-2.95745822106593405e5,0.5\n",
    );
    let output = run(&[
        "eval",
        &weights,
        "--term",
        "heft2",
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
    ]);
    assert!(output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("weight are ignored"));
    // "CSV UTF-8" from a spreadsheet: a byte-order mark before the header; the label
    // columns id and index take any text; JSON with a byte-order mark.
    let labelled = file(
        "labelled.csv",
        "\u{feff}id,s,t,index\nevt7,1e6,-2.95745822106593405e5,run 3/a\n",
    );
    let text = stdout(&run(&[
        "eval",
        &labelled,
        "--term",
        "heft2",
        "--format",
        "csv",
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
    ]));
    // After the inputs comment: the header and the row.
    let header: Vec<&str> = text.lines().nth(1).unwrap().split(',').collect();
    let values: Vec<&str> = text.lines().nth(2).unwrap().split(',').collect();
    let column = header.iter().position(|&name| name == "heft2").unwrap();
    assert!(relative(values[column].parse().unwrap(), 2.1754014903880943e-3) < 1e-12);
    let marked = file(
        "marked.json",
        "\u{feff}{\"s\": [1e6], \"t\": [-2.95745822106593405e5]}",
    );
    assert!(run(&["eval", &marked, "--term", "heft2"]).status.success());
    // A non-numeric value elsewhere names its column.
    let bad_value = file("bad_value.csv", "s,t\n1e6,minus\n");
    fails_with(
        &["eval", &bad_value, "--term", "heft2"],
        "'minus' in column 't' is not a number",
    );
    // '#' starts a comment only before the header: labels "#1" and "#2" keep their rows,
    // and a comment line after the header is an error, not a silently dropped point.
    let hash_labels = file(
        "hash_labels.csv",
        "# points of run 3\nid,s,t\n#1,1e6,-2.95745822106593405e5\n#2,4e5,-1e5\nA3,1e6,-2.95745822106593405e5\n",
    );
    let text = stdout(&run(&[
        "eval",
        &hash_labels,
        "--term",
        "heft2",
        "--format",
        "csv",
        OLD_CARD[0],
        OLD_CARD[1],
        OLD_CARD[2],
    ]));
    // After the inputs comment and the header.
    let rows: Vec<&str> = text.lines().skip(2).collect();
    assert_eq!(rows.len(), 3, "{text}");
    assert_eq!(rows[0].split(',').next(), Some("0"));
    assert_eq!(rows[2].split(',').next(), Some("2"));
    assert_eq!(
        rows[0].split(',').nth(column),
        rows[2].split(',').nth(column)
    );
    let late_comment = file(
        "late_comment.csv",
        "s,t\n1e6,-2.95745822106593405e5\n# end of the points\n",
    );
    fails_with(
        &["eval", &late_comment, "--term", "heft2"],
        "comment only before the header",
    );
    std::fs::remove_dir_all(&directory).unwrap();
}

/// `--work-budget`: a zero budget is refused before anything is evaluated, and an
/// explicit budget gives the default's numbers at a point that needs far less.
#[test]
fn work_budget_option() {
    fails_with(
        &["--work-budget", "0", "check", OLD_CARD[0], OLD_CARD[1], OLD_CARD[2]],
        "work budget must be at least one unit",
    );
    let check = |extra: &[&str]| {
        let mut arguments = vec!["check", OLD_CARD[0], OLD_CARD[1], OLD_CARD[2]];
        arguments.extend_from_slice(extra);
        let text = stdout(&run(&arguments));
        matrix_element(&text, "QCD=6 GGGHEW=1 GGGHEFT=1")
    };
    assert_eq!(check(&[]), check(&["--work-budget", "2000"]));
}

#[test]
fn check_validates_the_point_and_the_inputs() {
    // An outgoing gluon of mass 400 GeV and a Higgs boson of 600 GeV: rejected before
    // anything is evaluated, with any inputs.
    let bad = "500,0,0,500,500,0,0,-500,600,0,0,0,400,0,0,0";
    for card in [&[][..], &OLD_CARD[..]] {
        let mut arguments = vec!["check", "--process", "GGGHQCD^2==2", "--point", bad];
        arguments.extend_from_slice(card);
        fails_with(&arguments, "--point: kinematics");
    }
    // A valid user point gives the check-point value.
    let p = pp_hj::calculator::madgraph::check_point(125.09)
        .momenta
        .concat();
    let point: Vec<String> = p.iter().map(|x| format!("{x:e}")).collect();
    let point = point.join(",");
    let text = stdout(&run(&[
        "check",
        "--electroweak-reference",
        "--process",
        "GGGHQCD^2==2",
        "--point",
        &point,
    ]));
    assert!(relative(matrix_element(&text, "GGGHQCD=2"), 1.1756452683972119e-3) < 1e-9);
    // The check point needs mH < sqrt(s) = 1000 GeV (RAMBO gave NaN momenta).
    fails_with(
        &["check", "--process", "GGGHQCD^2==2", "--MH", "2000"],
        "0 <= mH < 1000",
    );
    // Negative numbers reach the validation instead of clap's 'unexpected argument'.
    fails_with(
        &["check", "--process", "GGGHQCD^2==2", "--precision", "-1e-5"],
        "precision",
    );
    fails_with(
        &[
            "form-factors",
            "--s",
            "4e5",
            "--t",
            "-1e5",
            "--contribution",
            "top",
            "--tolerance",
            "-1e-3",
        ],
        "tolerance",
    );
}

/// The fenced blocks of `language` in the section of DOCUMENTATION.md that starts with the
/// heading `heading`, up to the next heading of the same or a higher level.
fn readme_blocks(heading: &str, language: &str) -> Vec<String> {
    let readme =
        std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../DOCUMENTATION.md"))
            .expect("DOCUMENTATION.md at the repository root");
    let level = heading.chars().take_while(|&c| c == '#').count();
    let mut blocks = Vec::new();
    let mut inside_section = false;
    let mut block: Option<String> = None;
    // inside a fenced block of another language (its `#` lines are not headings)
    let mut other_block = false;
    for line in readme.lines() {
        if let Some(text) = block.as_mut() {
            if line == "```" {
                blocks.push(block.take().unwrap());
            } else {
                text.push_str(line);
                text.push('\n');
            }
            continue;
        }
        if other_block {
            other_block = line != "```";
            continue;
        }
        if line.starts_with("```") && line != format!("```{language}") {
            other_block = true;
            continue;
        }
        if line.starts_with('#') {
            let this = line.chars().take_while(|&c| c == '#').count();
            if line == heading {
                inside_section = true;
            } else if inside_section && this <= level {
                break;
            }
            continue;
        }
        if inside_section && line == format!("```{language}") {
            block = Some(String::new());
        }
    }
    assert!(!blocks.is_empty(), "no {language} block under '{heading}'");
    blocks
}

/// The Rust examples of DOCUMENTATION.md are the example programs `readme_api` and `readme_qcd`
/// (compiled and run with the examples), verbatim apart from their leading comment.
#[test]
fn readme_rust_examples_are_the_example_programs() {
    for (heading, example) in [
        ("### Rust", "readme_api.rs"),
        ("## QCD with exact top and bottom masses", "readme_qcd.rs"),
    ] {
        let blocks = readme_blocks(heading, "rust");
        assert_eq!(blocks.len(), 1, "{heading}");
        let source = std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(example)).unwrap();
        let body: String = source
            .lines()
            .skip_while(|line| line.starts_with("//!") || line.is_empty())
            .map(|line| format!("{line}\n"))
            .collect();
        assert_eq!(blocks[0], body, "DOCUMENTATION.md block under '{heading}' and examples/{example} differ");
    }
}

#[test]
fn readme_command_line_examples_run_as_written() {
    let directory = scratch("readme");
    let bin = Path::new(BINARY).parent().unwrap();
    let path = std::env::join_paths(std::iter::once(bin.to_path_buf()).chain(
        std::env::split_paths(&std::env::var_os("PATH").unwrap_or_default()),
    ))
    .unwrap();
    let mut outputs = Vec::new();
    for (index, block) in readme_blocks("### Command line", "sh").iter().enumerate() {
        // Each block runs as one script, its commands one after the other.
        let script = directory.join(format!("block{index}.sh"));
        write(&script, block);
        let turn = exclusive();
        let output = Command::new("sh")
            .arg("-e")
            .arg(&script)
            .current_dir(&directory)
            .env("PATH", &path)
            .output()
            .expect("sh runs");
        drop(turn);
        let text = stdout(&output);
        println!("--- block {index}:\n{block}{text}");
        outputs.push(text);
    }
    // The files the eval examples write.
    let values: Value =
        serde_json::from_str(&std::fs::read_to_string(directory.join("values.json")).unwrap())
            .unwrap();
    assert_eq!(values["points"], 2);
    let csv = std::fs::read_to_string(directory.join("values.csv")).unwrap();
    let header = csv.lines().find(|line| !line.starts_with('#')).unwrap();
    assert!(header.starts_with("index,heft2,heft2_error,heft2_met,top2,"));
    // The printed output of the first `pp_hj check` command: the documentation's text block is
    // the beginning of the first block's output, lines without numbers verbatim and the
    // matrix elements to 1e-12.
    let printed = &readme_blocks("### Command line", "text")[0];
    let actual: Vec<&str> = outputs[0].lines().collect();
    for (index, line) in printed.lines().enumerate() {
        let got = actual[index];
        if line.contains("Matrix element") {
            let number = |l: &str| -> f64 {
                l.rsplit('=')
                    .next()
                    .unwrap()
                    .split_whitespace()
                    .next()
                    .unwrap()
                    .replace('E', "e")
                    .parse()
                    .unwrap()
            };
            assert_eq!(
                line.rsplit_once('=').unwrap().0,
                got.rsplit_once('=').unwrap().0
            );
            assert!(
                relative(number(got), number(line)) < 1e-12,
                "{line} vs {got}"
            );
        } else {
            assert_eq!(line, got);
        }
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn qcd_check_subprocesses_and_form_factors() {
    // The QCD plugin's validation numbers: one loop to rounding (at the top mass of the
    // printed numbers, MT = ymt = 173.0547); the two-loop rows need a transport of the
    // masters to that top mass (minutes), switched off here (the ignored tests of
    // qcd_provider.rs run it).
    let text = qcd_check_without_transports(&["--qcd-region", "nodes", "qcd-check"]);
    assert!(text.contains("MT = 173.0547"), "{text}");
    for label in ["P50 g g > h g", "P60 d d~ > h g", "P70 d g > h d", "P80 g d > h d"] {
        let line = text.lines().find(|line| line.starts_with(label)).unwrap();
        let relative: f64 = line.split_whitespace().last().unwrap().parse().unwrap();
        assert!(relative.abs() < 1e-12, "{line}");
    }
    assert!(text.contains("not a stored node"), "{text}");
    // eval with a quark subprocess (grid masses by default) and an output mode.
    let directory = scratch("qcd");
    let input = directory.join("points.json");
    std::fs::write(&input, r#"{"s": [1.0e6, 2.0e5], "t": [-3.0e5, -5.0e4]}"#).unwrap();
    let input = input.to_str().unwrap();
    let values = |arguments: &[&str]| -> Vec<f64> {
        let output: Value = serde_json::from_str(&stdout(&run(arguments))).unwrap();
        output["terms"][0]["values"]
            .as_array()
            .unwrap()
            .iter()
            .map(|v| v.as_f64().unwrap())
            .collect()
    };
    let qg = values(&["eval", input, "--process", "d g > h d", "--term", "qcd1l2"]);
    let qbarg = values(&["eval", input, "--process", "d~ g > h d~", "--term", "|top+bottom|^2"]);
    assert_eq!(qg.len(), 2);
    for (a, b) in qg.iter().zip(&qbarg) {
        assert!((a / b - 1.0).abs() < 1e-13, "{a} vs {b}");
    }
    let laurent = values(&["--qcd-output", "laurent:2", "eval", input, "--process", "u u~ > h g", "--term", "top2"]);
    assert!(laurent.iter().all(|x| x.is_finite()));
    // two-loop pieces off the nodes with transports switched off: flagged points
    let flagged: Value = serde_json::from_str(&stdout(&run(&[
        "--qcd-region", "nodes", "eval", input, "--process", "d g > h d", "--term", "2Re(ytqcd top*)",
    ])))
    .unwrap();
    assert_eq!(flagged["met"][0], false);
    assert!(flagged["failures"][0].as_str().unwrap().contains("not a stored node"), "{flagged}");
    fails_with(&["eval", input, "--process", "d u~ > h g", "--term", "top2"], "flavours");
    fails_with(&["--qcd-output", "orders:5,0", "eval", input, "--term", "top2"], "amplitude orders");
    // Form factors in both normalisations.
    let ff: Value = serde_json::from_str(&stdout(&run(&[
        "qcd-form-factors", "--process", "g d > h d", "--s", "1e6", "--t", "-2.9575e5",
        "--contribution", "bottom", "--eps-order", "2", "--plugin",
    ])))
    .unwrap();
    assert_eq!(ff["channel"], "qqhg2");
    assert_eq!(ff["MH"], 125.0);
    assert_eq!(ff["ymb"], 4.2);
    assert_eq!(ff["form_factors"].as_array().unwrap().len(), 2);
    // g g > H g at one loop beyond eps^0: the one-loop masters transported from the
    // shipped subset (about a second)
    let gg: Value = serde_json::from_str(&stdout(&run(&[
        "qcd-form-factors", "--s", "1e6", "--t", "-3e5", "--eps-order", "1",
    ])))
    .unwrap();
    let form_factors = gg["form_factors"].as_array().unwrap();
    assert_eq!(form_factors.len(), 4);
    assert!(form_factors.iter().all(|f| f["re"].as_f64().unwrap().is_finite() && f["error"].as_f64().unwrap() < 1e-6 * f["re"].as_f64().unwrap().hypot(f["im"].as_f64().unwrap()).max(1e-300)), "{gg}");
    std::fs::remove_dir_all(&directory).ok();
}

/// One default parameter set whatever the terms, single inputs on top of the base, echoed
/// inputs, the per-point scale and the help texts.
#[test]
fn one_default_parameter_set_and_echoed_inputs() {
    let directory = scratch("defaults");
    let input = directory.join("points.json");
    std::fs::write(&input, r#"{"s": [1.0e6, 2.0e5], "t": [-2.9575258459929121e5, -5.0e4]}"#).unwrap();
    let input = input.to_str().unwrap();
    let evaluate = |arguments: &[&str]| -> Value { serde_json::from_str(&stdout(&run(arguments))).unwrap() };
    for process in ["g g > h g", "d g > h d"] {
        let alone = evaluate(&["eval", input, "--process", process, "--term", "|top|^2"]);
        let together = evaluate(&["eval", input, "--process", process, "--term", "|top|^2", "--term", "|bottom|^2"]);
        assert_eq!(alone["terms"][0]["values"], together["terms"][0]["values"], "{process}");
        assert_eq!(alone["inputs"]["MH"], 125.0);
        // 125 sqrt(23/12), correctly rounded to binary64.
        assert_eq!(alone["inputs"]["MT"], 173.05466381079322);
        // The coupling orders are those of the g g > H g plugin only.
        let orders = &alone["terms"][0]["orders"];
        if process == "g g > h g" {
            assert_eq!(orders, "GGGHQCD^2==2");
        } else {
            assert!(orders.is_null(), "{orders}");
        }
    }
    // One mass option changes that mass only.
    let one = evaluate(&["--MT", "173.0547", "eval", input, "--process", "d g > h d", "--term", "top2"]);
    assert_eq!((one["inputs"]["MH"].as_f64(), one["inputs"]["MT"].as_f64()), (Some(125.0), Some(173.0547)));
    assert_eq!(one["inputs"]["ymt"], 173.05466381079322);
    // qcd-check with the card's top mass: single inputs apply on top of the validation card
    // (the two-loop rows need a transport to the validation point: switched off here).
    let text = qcd_check_without_transports(&["--MT", "173.05466381079324", "--ymt", "173.05466381079324", "--qcd-region", "nodes", "qcd-check"]);
    assert!(text.contains("MH = 125,"), "{text}");
    for label in ["P50 g g > h g", "P60 d d~ > h g", "P70 d g > h d", "P80 g d > h d"] {
        let line = text.lines().find(|line| line.starts_with(label)).unwrap();
        let relative: f64 = line.split_whitespace().last().unwrap().parse().unwrap();
        assert!((2e-7..6e-7).contains(&-relative), "{line}");
    }
    fails_with(&["--electroweak-reference", "qcd-check"], "does not apply");
    // A mu_r column sets the QCD scale point by point; with --qcd-mu-r it is refused.
    let scaled = directory.join("scaled.json");
    std::fs::write(&scaled, r#"{"s": [1.0e6, 2.0e5], "t": [-2.9575258459929121e5, -5.0e4], "alpha_s": [0.118, 0.118], "mu_r": [250.0, 250.0]}"#).unwrap();
    let scaled = scaled.to_str().unwrap();
    let column = evaluate(&["--qcd-output", "orders:1,0", "eval", scaled, "--process", "d d~ > h g", "--term", "top2"]);
    let option = evaluate(&["--qcd-output", "orders:1,0", "--qcd-mu-r", "250", "eval", input, "--process", "d d~ > h g", "--term", "top2"]);
    assert_eq!(column["terms"][0]["values"], option["terms"][0]["values"]);
    assert!(column["inputs"]["qcd"].get("mu_r").is_none(), "{}", column["inputs"]);
    assert_eq!(column["mu_r"], serde_json::json!([250.0, 250.0]));
    assert_eq!(option["inputs"]["qcd"]["mu_r"], 250.0);
    assert!(option["inputs"]["qcd"].get("mu_m").is_none(), "mu_m follows mu_r: {}", option["inputs"]);
    // The QCD options are echoed under their names, as valid input, also on the CSV line.
    let mixed = evaluate(&["--mass-scheme", "on-shell", "--bottom-mass-scheme", "msbar", "eval", scaled, "--process", "d d~ > h g", "--term", "top2"]);
    for (key, scheme) in [("mass_scheme", "on-shell"), ("yukawa_scheme", "msbar"), ("bottom_mass_scheme", "msbar"), ("bottom_yukawa_scheme", "msbar")] {
        assert_eq!(mixed["inputs"]["qcd"][key], scheme, "{key}");
    }
    let csv = stdout(&run(&["--mass-scheme", "on-shell", "--bottom-mass-scheme", "msbar", "eval", scaled, "--process", "d d~ > h g", "--term", "top2", "--format", "csv"]));
    let echo = csv.lines().find(|line| line.starts_with('#')).expect("the inputs line");
    let (_, pairs) = echo.split_once("inputs: ").expect("the inputs after the process");
    for pair in pairs.split_whitespace() {
        assert!(pair.split_once('=').is_some_and(|(k, v)| !k.is_empty() && !v.is_empty()), "{pair} in {echo}");
    }
    assert!(!echo.contains("qcd.mu_r=") && echo.contains("qcd.bottom_mass_scheme=msbar"), "{echo}");
    fails_with(&["--qcd-mu-r", "125", "eval", scaled, "--process", "d d~ > h g", "--term", "top2"], "mu_r column");
    // The help texts.
    let help = stdout(&run(&["--help"])).split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(help.contains("p p > H j") && help.contains("--electroweak-reference"), "{help}");
    assert!(!help.contains("qcd-grid"));
    assert!(help.contains("MT, MZ, MH, ymt, MB and ymb"), "{help}");
    std::fs::remove_dir_all(&directory).ok();
}

#[test]
fn qcd_two_loop_pieces_at_grid_nodes_from_the_banks() {
    // Two nodes of the shipped QCD bank subset: sqrt(s) = 999 GeV (the bank holds the
    // crossed point) and 1005 GeV.
    let banks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/cache/qcd");
    let banks = banks.to_str().unwrap();
    let directory = scratch("qcd_nodes");
    let input = directory.join("nodes.json");
    let (s2, t2) = (1005.0f64 * 1005.0, -(1005.0f64 * 1005.0 - 15625.0) * 535.0 / 1400.0);
    std::fs::write(&input, format!(r#"{{"s": [998001.0, {s2:e}], "t": [-653280.04, {t2:e}]}}"#)).unwrap();
    let input = input.to_str().unwrap();
    let evaluate = |arguments: &[&str]| -> Value { serde_json::from_str(&stdout(&run(arguments))).unwrap() };
    let values = |document: &Value| -> Vec<f64> {
        document["terms"][0]["values"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect()
    };
    let term = "2Re((ytqcd+ytmt) top*)";
    let orders = evaluate(&["--qcd-bank", banks, "eval", input, "--process", "d g > h d", "--term", term]);
    let remainder = evaluate(&["--qcd-bank", banks, "--qcd-output", "remainder", "eval", input, "--process", "d g > h d", "--term", term]);
    assert_eq!(remainder["inputs"]["qcd"]["output"], "remainder");
    assert!(remainder["inputs"]["qcd"].get("mu_m").is_none(), "mu_m follows mu_r");
    for (a, b) in values(&orders).iter().zip(values(&remainder)) {
        assert!(a.is_finite() && b.is_finite() && (a - b).abs() > 1e-6 * a.abs(), "{a} {b}");
    }
    // a separate scale of the MSbar masses moves the two-loop values
    let shifted = evaluate(&["--qcd-bank", banks, "--qcd-mu-m", "80", "eval", input, "--process", "d g > h d", "--term", term]);
    assert_eq!(shifted["inputs"]["qcd"]["mu_m"], 80.0);
    assert_ne!(values(&shifted), values(&orders));
    // g g > H g one loop beyond eps^0 at the nodes
    let laurent = evaluate(&["--qcd-bank", banks, "--qcd-output", "laurent:2", "eval", input, "--term", "top2"]);
    assert!(values(&laurent).iter().all(|x| x.is_finite() && *x > 0.0));
    fails_with(
        &["--qcd-bank", banks, "--qcd-output", "remainder", "eval", input, "--term", "|ytqcd|^2"],
        "not defined",
    );
    // off the nodes with transports switched off: eval flags the point (exit status 0)
    let off = directory.join("off.json");
    std::fs::write(&off, r#"{"s": [1.0e6], "t": [-3.0e5]}"#).unwrap();
    let flagged = evaluate(&["--qcd-bank", banks, "--qcd-region", "nodes", "eval", off.to_str().unwrap(), "--term", term]);
    assert_eq!(flagged["met"][0], false);
    assert!(flagged["failures"][0].as_str().unwrap().contains("not a stored node"), "{flagged}");
    // the amplitude-level remainder
    let ff: Value = serde_json::from_str(&stdout(&run(&[
        "--qcd-bank", banks, "qcd-form-factors", "--process", "g d > h d", "--s", "998001", "--t", "-653280.04",
        "--contribution", "ytqcd", "--remainder",
    ])))
    .unwrap();
    assert_eq!(ff["eps_order"], "remainder");
    assert_eq!(ff["form_factors"].as_array().unwrap().len(), 2);
    assert!(ff["form_factors"][0]["re"].as_f64().unwrap().is_finite());
    std::fs::remove_dir_all(&directory).ok();
}
