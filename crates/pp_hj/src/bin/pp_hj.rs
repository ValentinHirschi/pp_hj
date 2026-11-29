//! `pp_hj`: command-line interface of the pp_hj matrix elements.
//!
//! ```text
//! pp_hj check --legacy-card                       # the old MadGraph standalone check output
//! pp_hj check --process "g g > H g GGGHQCD^2==2"  # another coupling-order selection
//! pp_hj eval points.json --term heft2 --term top2 --output values.csv
//! pp_hj --precision 1e-7 eval points.csv --term ew_heft  # another precision target
//! pp_hj form-factors --s 1e6 --t -2.95745822106593405e5 --contribution w --old-layout
//! pp_hj terms | pp_hj licence | pp_hj bank
//! ```
//!
//! Run `pp_hj help <command>` for the options. Errors go to standard error with exit
//! status 1; a closed output pipe ends the program with status 0. Input is checked before
//! anything is evaluated: momenta (also with `--legacy-card`), the lengths of the
//! `alpha_s` and `mu_r` columns, the CSV header and an input without points are errors.

use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use clap::{Args, Parser, Subcommand, ValueEnum};
use serde_json::{Value, json};

use pp_hj::calculator::madgraph::{
    self, GGHG_CONTRIBUTIONS, Process, check_point_ggh, matrix_element_line, momentum_table,
    parse_param_card, parse_process, split_orders, total_lines, try_check_point,
};
use pp_hj::calculator::terms::Pair;
use pp_hj::calculator::{
    Calculator, CalculatorBuilder, GgHOptions, NamedTerm, Points, licence_status,
};
use pp_hj::ew::engine::SnapConvention;
use pp_hj::ggh::{EpsOrder, EwLoops};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::{SmInputs, decimal};
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Error};

/// The default selection of `pp_hj check`: example f) of the old instructions.
const DEFAULT_PROCESS: &str = "g g > H g GGGHEFT^2==1 GGGHEW^2==1 QCD^2==6";

/// The precision target of `pp_hj check --legacy-card` unless `--precision` is given.
const LEGACY_CHECK_PRECISION: f64 = 1e-12;

#[derive(Parser)]
#[command(
    name = "pp_hj",
    version,
    about = "Squared matrix elements of g g > H g and g g > H: HEFT, finite-top one loop, \
             two-loop mixed QCD-EW",
    long_about = None
)]
struct Cli {
    #[command(flatten)]
    global: Global,
    #[command(subcommand)]
    command: Command,
}

#[derive(Args)]
struct Global {
    /// Read aEWM1, Gf, aS, MT, MZ, MH and ymt from a MadGraph param_card.dat
    /// (inputs it lacks keep their defaults)
    #[arg(long, global = true, value_name = "PATH")]
    param_card: Option<PathBuf>,
    /// The old plugin's param_card (aEWM1 = 132.2319) and the old convention for the
    /// electroweak mass ratios: reproduces the old numbers
    #[arg(long, global = true)]
    legacy_card: bool,
    /// Inverse electromagnetic coupling
    #[arg(
        long = "aEWM1",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    aewm1: Option<String>,
    /// Fermi constant in GeV^-2
    #[arg(
        long = "Gf",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    gf: Option<String>,
    /// Z mass in GeV
    #[arg(
        long = "MZ",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    mz: Option<String>,
    /// Higgs mass in GeV
    #[arg(
        long = "MH",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    mh: Option<String>,
    /// Top mass in the loop in GeV
    #[arg(
        long = "MT",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    mt: Option<String>,
    /// Top Yukawa mass in GeV
    #[arg(
        long = "ymt",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    ymt: Option<String>,
    /// Reference strong coupling (used where no per-point value is given)
    #[arg(
        long = "alpha-s",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    alpha_s: Option<String>,
    /// Relative precision target on every quantity [default: 1e-5; 1e-12 for check
    /// --legacy-card]
    #[arg(long, global = true, value_name = "TARGET", allow_hyphen_values = true)]
    precision: Option<f64>,
    /// Number of threads
    #[arg(long, global = true, default_value_t = 1)]
    threads: usize,
    /// Additional bank file or directory of *.pphj files (repeatable); searched before
    /// $PP_HJ_CACHE_DIR and the shipped bank
    #[arg(long = "bank", global = true, value_name = "PATH")]
    banks: Vec<PathBuf>,
    /// Use only the --bank paths (not $PP_HJ_CACHE_DIR and the shipped bank)
    #[arg(long, global = true)]
    no_default_banks: bool,
    /// Relative tolerance of the momentum checks [default: 1e-6]
    #[arg(
        long,
        global = true,
        value_name = "TOLERANCE",
        allow_hyphen_values = true
    )]
    momentum_tolerance: Option<f64>,
    /// How the electroweak engine treats the ratios mH^2/mV^2 [default: exact; keep-st
    /// with --legacy-card]: exact (no snapping), keep-st (the old code's: snap to the
    /// stored ratio keeping s and t) or keep-tu (snap keeping t and u). With keep-st or
    /// keep-tu the snapped point is the point evaluated
    #[arg(long, global = true, value_enum, value_name = "CONVENTION")]
    snap_convention: Option<SnapArg>,
    /// Deterministic work budget of every electroweak point, in kernel-chart units
    /// (about 10 ms of one core each) [default: 15000]: counted from what the transports
    /// do, so results do not depend on the machine's load; a point that uses it up
    /// returns its best value, flagged when it misses the target. Below 46 only points
    /// stored in the bank are served (a transport needs one chart at the MPFR price)
    #[arg(long, global = true, value_name = "UNITS")]
    work_budget: Option<u64>,
}

#[derive(Clone, Copy, ValueEnum, PartialEq, Eq)]
enum SnapArg {
    Exact,
    KeepSt,
    KeepTu,
}

impl From<SnapArg> for SnapConvention {
    fn from(value: SnapArg) -> Self {
        match value {
            SnapArg::Exact => SnapConvention::Exact,
            SnapArg::KeepSt => SnapConvention::KeepST,
            SnapArg::KeepTu => SnapConvention::KeepTU,
        }
    }
}

#[derive(Subcommand)]
enum Command {
    /// Print the evaluation at MadGraph's check point in the layout of the old
    /// standalone `check` program
    Check(CheckArgs),
    /// Evaluate a batch of momenta or invariants from a JSON or CSV file
    Eval(EvalArgs),
    /// Print the form factors at one point (optionally in the old scripts' layout)
    FormFactors(FormFactorArgs),
    /// List the named quantities with their identifiers and old coupling orders
    Terms,
    /// Show whether Symbolica runs licensed
    Licence,
    /// Show the point bank: sources and record counts
    Bank,
}

#[derive(Args)]
struct CheckArgs {
    /// The old generate command or its coupling orders, e.g.
    /// "g g > H g GGGHQCD^2==2" or "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6"
    #[arg(long, default_value = DEFAULT_PROCESS)]
    process: String,
    /// One helicity configuration (index 0..7 in MadGraph order, or a pattern such as
    /// "+-+" for l1 l2 l4), or "all" for each of the eight
    #[arg(long, value_name = "SELECTION")]
    helicity: Option<String>,
    /// Another g g > H g point: 16 comma-separated numbers (p1, p2, pH, pg; E, px, py,
    /// pz each)
    #[arg(long, value_name = "MOMENTA", allow_hyphen_values = true)]
    point: Option<String>,
    /// g g > H: renormalisation scale (default MH; the old constants need MU_R = MH)
    #[arg(long, value_name = "GEV", allow_hyphen_values = true)]
    mu_r: Option<f64>,
    /// g g > H: eps_order_HEFT (0, -1 or -2)
    #[arg(long, default_value_t = 0, allow_hyphen_values = true)]
    eps_order: i32,
    /// g g > H: n_loops_EW (2, 3 or 99)
    #[arg(long, default_value_t = 99)]
    ew_loops: u32,
}

#[derive(Clone, Copy, ValueEnum, PartialEq, Eq)]
enum FileFormat {
    Json,
    Csv,
}

#[derive(Args)]
struct EvalArgs {
    /// Input file ("-" for standard input). JSON: {"momenta": [[16 numbers], ...]} or
    /// {"s": [...], "t": [...], "u": [...]}, optional "alpha_s" and "mu_r" arrays with
    /// one value per point. CSV: a header, then at least one row; columns s, t (and u)
    /// for invariants (other columns are ignored), otherwise exactly 16 momentum columns
    /// in MadGraph order; optional columns alpha_s and mu_r, and labels index and id
    /// (any text, ignored); lines starting with # before the header are comments, after
    /// it every line is a row
    input: PathBuf,
    /// Quantities to evaluate (repeatable): names (|EW|^2, 2Re(EW HEFT*)), identifiers
    /// (ew2, ew_heft) or old coupling orders (GGGHEW^2==1 GGGHEFT^2==1)
    #[arg(long = "term", required = true, value_name = "TERM")]
    terms: Vec<String>,
    /// Input format [default: from the file extension, else JSON]
    #[arg(long, value_enum)]
    input_format: Option<FileFormat>,
    /// Output file [default: standard output]
    #[arg(long, short)]
    output: Option<PathBuf>,
    /// Output format [default: from the output extension, else JSON]
    #[arg(long, value_enum)]
    format: Option<FileFormat>,
    /// One helicity configuration (index 0..7 or a pattern such as "+-+")
    #[arg(long, value_name = "SELECTION")]
    helicity: Option<String>,
    /// Grow the bank with the electroweak engine's transport results and append them to
    /// DIR/grown_planar.pphj and DIR/grown_nonplanar.pphj at the end
    #[arg(long, value_name = "DIR")]
    grow_bank: Option<PathBuf>,
}

#[derive(Clone, Copy, ValueEnum, PartialEq, Eq)]
enum ContributionArg {
    Heft,
    Top,
    W,
    Z,
    All,
}

#[derive(Args)]
struct FormFactorArgs {
    /// s in GeV^2
    #[arg(long, allow_hyphen_values = true)]
    s: f64,
    /// t in GeV^2
    #[arg(long, allow_hyphen_values = true)]
    t: f64,
    /// u in GeV^2 [default: MH^2 - s - t]
    #[arg(long, allow_hyphen_values = true)]
    u: Option<f64>,
    /// Which contribution
    #[arg(long, value_enum, default_value_t = ContributionArg::All)]
    contribution: ContributionArg,
    /// Print each contribution as the old scripts did: START_OUTPUT_STREAM, the four
    /// real parts, the four imaginary parts, END_OUTPUT_STREAM
    #[arg(long)]
    old_layout: bool,
    /// Relative tolerance on the amplitude [default: 0.25 x the precision target]
    #[arg(long, allow_hyphen_values = true)]
    tolerance: Option<f64>,
    /// Print JSON
    #[arg(long)]
    json: bool,
}

/// An error of the command line or of the computation.
struct Failure(String);

impl From<Error> for Failure {
    fn from(error: Error) -> Self {
        Failure(error.to_string())
    }
}

impl From<std::io::Error> for Failure {
    fn from(error: std::io::Error) -> Self {
        Failure(format!("I/O: {error}"))
    }
}

type Outcome<T> = std::result::Result<T, Failure>;

fn fail<T>(message: impl Into<String>) -> Outcome<T> {
    Err(Failure(message.into()))
}

/// Standard output that ends the program quietly when the reader goes away.
fn emit(text: &str) -> Outcome<()> {
    let mut out = std::io::stdout().lock();
    match out.write_all(text.as_bytes()).and_then(|()| out.flush()) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::BrokenPipe => std::process::exit(0),
        Err(error) => Err(error.into()),
    }
}

impl Global {
    fn inputs(&self) -> Outcome<(SmInputs, Option<madgraph::ParamCard>)> {
        let mut inputs = if self.legacy_card {
            SmInputs::legacy_param_card()
        } else {
            SmInputs::pp_hj_default()
        };
        let mut card = None;
        if let Some(path) = &self.param_card {
            let text = std::fs::read_to_string(path)
                .map_err(|e| Failure(format!("cannot read {}: {e}", path.display())))?;
            let parsed = parse_param_card(&text, &inputs)?;
            if !parsed.missing.is_empty() {
                eprintln!(
                    "pp_hj: {} does not set {}; the defaults are kept",
                    path.display(),
                    parsed.missing.join(", ")
                );
            }
            inputs = parsed.inputs.clone();
            card = Some(parsed);
        }
        let overrides = [
            (&self.aewm1, &mut inputs.aewm1),
            (&self.gf, &mut inputs.gf),
            (&self.mz, &mut inputs.mz),
            (&self.mh, &mut inputs.mh),
            (&self.mt, &mut inputs.mt),
            (&self.ymt, &mut inputs.ymt),
            (&self.alpha_s, &mut inputs.alpha_s),
        ];
        for (text, slot) in overrides {
            if let Some(text) = text {
                *slot = decimal(text)?;
            }
        }
        Ok((inputs, card))
    }

    fn builder(
        &self,
        precision: Option<f64>,
    ) -> Outcome<(CalculatorBuilder, Option<madgraph::ParamCard>)> {
        let (inputs, card) = self.inputs()?;
        let mut builder = Calculator::builder();
        if self.legacy_card {
            builder = builder.legacy_param_card();
        }
        builder = builder
            .inputs(inputs)
            .threads(self.threads)
            .default_banks(!self.no_default_banks);
        if let Some(target) = self.precision.or(precision) {
            builder = builder.precision_target(target);
        }
        for path in &self.banks {
            builder = builder.bank(path.clone());
        }
        if let Some(tolerance) = self.momentum_tolerance {
            builder = builder.momentum_tolerance(tolerance);
        }
        if let Some(convention) = self.snap_convention {
            builder = builder.snap_convention(convention.into());
        }
        if let Some(units) = self.work_budget {
            builder = builder.work_budget(units);
        }
        Ok((builder, card))
    }
}

/// Parse a helicity selection: an index 0..7 or a pattern of three signs.
fn parse_helicity(text: &str) -> Outcome<HelicityConfiguration> {
    if let Ok(index) = text.trim().parse::<usize>() {
        return Ok(HelicityConfiguration::from_index(index)?);
    }
    let signs: Vec<i8> = text
        .trim()
        .chars()
        .filter(|c| !c.is_whitespace() && *c != ',')
        .map(|c| match c {
            '+' => Ok(1),
            '-' => Ok(-1),
            _ => Err(Failure(format!(
                "'{text}' is not a helicity configuration (an index 0..7 or three signs such as +-+)"
            ))),
        })
        .collect::<Outcome<_>>()?;
    match signs.as_slice() {
        [l1, l2, l4] => Ok(HelicityConfiguration::new(*l1, *l2, *l4)?),
        _ => fail(format!(
            "'{text}' is not a helicity configuration (an index 0..7 or three signs such as +-+)"
        )),
    }
}

fn eps_order(value: i32) -> Outcome<EpsOrder> {
    match value {
        0 => Ok(EpsOrder::Finite),
        -1 => Ok(EpsOrder::SinglePole),
        -2 => Ok(EpsOrder::DoublePole),
        other => fail(format!("eps_order_HEFT must be 0, -1 or -2, got {other}")),
    }
}

fn ew_loops(value: u32) -> Outcome<EwLoops> {
    match value {
        2 => Ok(EwLoops::TwoLoop),
        3 => Ok(EwLoops::ThreeLoop),
        99 => Ok(EwLoops::Both),
        other => fail(format!("n_loops_EW must be 2, 3 or 99, got {other}")),
    }
}

fn check(global: &Global, args: &CheckArgs) -> Outcome<()> {
    let (process, constraints) = parse_process(&args.process)?;
    let listing = split_orders(process, &constraints)?;
    let legacy_precision = global.legacy_card.then_some(LEGACY_CHECK_PRECISION);
    let (builder, card) = global.builder(legacy_precision)?;
    let calculator = builder.build()?;
    let mh = calculator.parameters().mh();
    match process {
        Process::GgH => {
            if args.helicity.is_some() || args.point.is_some() {
                return fail("--helicity and --point apply to g g > H g only");
            }
            let mut options = GgHOptions {
                mu_r: args.mu_r.or(card.as_ref().and_then(|c| c.mu_r)),
                eps_order: eps_order(args.eps_order)?,
                ew_loops: ew_loops(args.ew_loops)?,
                alpha_s: None,
            };
            if let Some(card) = &card {
                if let Some(loops) = card.n_loops_ew {
                    options.ew_loops = ew_loops(loops.round() as u32)?;
                }
                if let Some(order) = card.eps_order_heft {
                    options.eps_order = eps_order(order.round() as i32)?;
                }
            }
            let mut text = momentum_table(&check_point_ggh(mh));
            let mut total = 0.0;
            for (index, entry) in listing.entries.iter().enumerate() {
                let value = calculator.ggh_pairs(&entry.pairs, &options)?;
                if entry.chosen {
                    total += value;
                }
                text.push_str(&matrix_element_line(index + 1, &entry.label, value));
                text.push('\n');
            }
            text.push_str(&total_lines(total, process.external()));
            text.push_str(" -----------------------------\n");
            emit(&text)
        }
        Process::GgHg => {
            let point = match &args.point {
                Some(numbers) => {
                    let values: Vec<f64> = numbers
                        .split(',')
                        .map(|x| {
                            x.trim()
                                .parse::<f64>()
                                .map_err(|_| Failure(format!("'{x}' is not a number in --point")))
                        })
                        .collect::<Outcome<_>>()?;
                    if values.len() != 16 {
                        return fail(format!("--point needs 16 numbers, got {}", values.len()));
                    }
                    pp_hj::kinematics::PhaseSpacePoint::from_slice(&values)?
                }
                None => try_check_point(mh)?,
            };
            // Validate the point in both modes (on-shell gluons, pH^2 = mH^2, momentum
            // conservation, physical invariants) before anything is evaluated.
            let mh2 = calculator.parameters().mh2();
            point
                .checked_mandelstam(&mh2, &calculator.momentum_tolerance())
                .map_err(|error| Failure(format!("--point: {error}")))?;
            // The old code passed (p1 + p2)^2 and (p1 - pg)^2 to its form-factor scripts;
            // the legacy mode uses exactly these, otherwise the momenta are converted with
            // stable products.
            let points = if global.legacy_card {
                let legacy = point.legacy_invariants(&mh2);
                calculator.invariants(vec![legacy.s], vec![legacy.t])?
            } else {
                calculator.momenta(&point.momenta.concat())?
            };
            let quantities: Vec<NamedTerm> = listing
                .entries
                .iter()
                .map(|entry| {
                    let pairs: std::collections::BTreeSet<Pair> = entry
                        .pairs
                        .iter()
                        .map(|&(i, j)| (GGHG_CONTRIBUTIONS[i], GGHG_CONTRIBUTIONS[j]))
                        .collect();
                    NamedTerm::from_pairs(&pairs)
                })
                .collect::<pp_hj::Result<_>>()?;
            let selections: Vec<(Option<HelicityConfiguration>, HelicitySelection)> =
                match args.helicity.as_deref() {
                    None => vec![(None, HelicitySelection::Summed)],
                    Some("all") => HelicityConfiguration::ALL
                        .iter()
                        .map(|&c| (Some(c), HelicitySelection::Configuration(c)))
                        .collect(),
                    Some(text) => {
                        let c = parse_helicity(text)?;
                        vec![(Some(c), HelicitySelection::Configuration(c))]
                    }
                };
            let mut text = momentum_table(&point.momenta);
            let mut sums = vec![0.0; quantities.len()];
            for (configuration, selection) in &selections {
                let evaluation = calculator.evaluate_detailed(
                    &quantities,
                    &points,
                    AlphaS::Reference,
                    *selection,
                )?;
                if let Some(failure) = evaluation.failures[0].as_ref() {
                    return fail(failure.clone());
                }
                if let Some(c) = configuration {
                    text.push_str(&format!(
                        " Helicity configuration {} (index {}, l1 l2 l4 = {} {} {})\n",
                        c,
                        c.index(),
                        c.l1(),
                        c.l2(),
                        c.l4()
                    ));
                }
                let mut total = 0.0;
                for (index, entry) in listing.entries.iter().enumerate() {
                    let value = evaluation.values[index][0];
                    sums[index] += value;
                    if entry.chosen {
                        total += value;
                    }
                    text.push_str(&matrix_element_line(index + 1, &entry.label, value));
                    text.push('\n');
                }
                text.push_str(&total_lines(total, process.external()));
                text.push_str(" -----------------------------\n");
                if !evaluation.met[0] {
                    eprintln!(
                        "pp_hj: the precision target {:e} was not met (estimated relative errors: {})",
                        evaluation.precision_target,
                        evaluation
                            .relative_errors
                            .iter()
                            .map(|e| format!("{:.2e}", e[0]))
                            .collect::<Vec<_>>()
                            .join(", ")
                    );
                }
            }
            if selections.len() == 8 {
                text.push_str(" Sum over the eight helicity configurations:\n");
                for (index, entry) in listing.entries.iter().enumerate() {
                    text.push_str(&matrix_element_line(index + 1, &entry.label, sums[index]));
                    text.push('\n');
                }
            }
            emit(&text)
        }
    }
}

/// The columns of an evaluation input.
struct Batch {
    points: Points,
    alpha_s: Option<Vec<f64>>,
    mu_r: Option<Vec<f64>>,
}

impl Batch {
    /// At least one point, and one `alpha_s` and `mu_r` value per point.
    fn check(self) -> Outcome<Self> {
        let n = self.points.len();
        if n == 0 {
            return fail("the input has no points");
        }
        for (name, column) in [("alpha_s", &self.alpha_s), ("mu_r", &self.mu_r)] {
            if let Some(values) = column
                && values.len() != n
            {
                return fail(format!("{name} has {} values for {n} points", values.len()));
            }
        }
        Ok(self)
    }
}

/// CSV columns that are not momenta.
const RESERVED_COLUMNS: [&str; 4] = ["alpha_s", "mu_r", "index", "id"];

/// CSV columns that label a point: any text, not parsed and not used.
const LABEL_COLUMNS: [&str; 2] = ["index", "id"];

/// A CSV column name: a letter or `_`, then letters, digits, `_`, `.` or `-`.
fn plain_column_name(name: &str) -> bool {
    let mut chars = name.chars();
    chars
        .next()
        .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '.' | '-'))
}

fn numbers(value: &Value, what: &str) -> Outcome<Vec<f64>> {
    let Some(list) = value.as_array() else {
        return fail(format!("\"{what}\" must be an array of numbers"));
    };
    list.iter()
        .enumerate()
        .map(|(index, x)| {
            x.as_f64()
                .ok_or_else(|| Failure(format!("\"{what}\"[{index}] is not a number")))
        })
        .collect()
}

fn read_json(text: &str, calculator: &Calculator) -> Outcome<Batch> {
    // A UTF-8 byte-order mark (as some editors write) is not JSON.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let value: Value =
        serde_json::from_str(text).map_err(|e| Failure(format!("invalid JSON: {e}")))?;
    let Some(object) = value.as_object() else {
        return fail("the JSON input must be an object with \"momenta\" or \"s\" and \"t\"");
    };
    let optional = |key: &str| -> Outcome<Option<Vec<f64>>> {
        object.get(key).map(|v| numbers(v, key)).transpose()
    };
    let points = if let Some(momenta) = object.get("momenta") {
        let Some(rows) = momenta.as_array() else {
            return fail("\"momenta\" must be an array of points");
        };
        let mut flat = Vec::with_capacity(16 * rows.len());
        for (index, row) in rows.iter().enumerate() {
            // A point is 16 numbers or 4 four-vectors.
            let values: Vec<f64> = match row.as_array() {
                Some(items) if items.iter().all(Value::is_array) => {
                    let mut values = Vec::new();
                    for item in items {
                        values.extend(numbers(item, &format!("momenta[{index}]"))?);
                    }
                    values
                }
                _ => numbers(row, &format!("momenta[{index}]"))?,
            };
            if values.len() != 16 {
                return fail(format!(
                    "momenta[{index}] has {} numbers instead of 16",
                    values.len()
                ));
            }
            flat.extend(values);
        }
        calculator.momenta(&flat)?
    } else if let (Some(s), Some(t)) = (object.get("s"), object.get("t")) {
        let (s, t) = (numbers(s, "s")?, numbers(t, "t")?);
        match optional("u")? {
            Some(u) => calculator.invariants_with_u(s, t, u)?,
            None => calculator.invariants(s, t)?,
        }
    } else {
        return fail("the JSON input needs \"momenta\" or \"s\" and \"t\"");
    };
    Batch {
        points,
        alpha_s: optional("alpha_s")?,
        mu_r: optional("mu_r")?,
    }
    .check()
}

fn read_csv(text: &str, calculator: &Calculator) -> Outcome<Batch> {
    // Spreadsheet programs write "CSV UTF-8" with a byte-order mark before the header.
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    // Lines starting with '#' are comments only before the header. After it every
    // non-empty line is a data row, so a label such as "#1" in the id or index column
    // keeps its row, and a stray comment is an error instead of a silently lost point.
    let mut lines = text.lines().map(str::trim).filter(|line| !line.is_empty());
    let Some(header) = lines.by_ref().find(|line| !line.starts_with('#')) else {
        return fail("the CSV input is empty");
    };
    let comment_hint = |line: &str| {
        if line.starts_with('#') {
            " (a line starting with '#' is a comment only before the header)"
        } else {
            ""
        }
    };
    let names: Vec<String> = header
        .split(',')
        .map(|name| name.trim().to_ascii_lowercase())
        .collect();
    if names.iter().all(|name| name.parse::<f64>().is_ok()) {
        return fail(
            "the CSV input needs a header row (columns s,t[,u] or 16 momentum columns, optional alpha_s and mu_r)",
        );
    }
    if let Some(bad) = names.iter().find(|name| !plain_column_name(name)) {
        return fail(format!(
            "the CSV header field '{bad}' is not a column name (a letter or _, then letters, \
             digits, _, . or -); for JSON input use --input-format json"
        ));
    }
    for (index, name) in names.iter().enumerate() {
        if names[..index].contains(name) {
            return fail(format!("the CSV header names the column '{name}' twice"));
        }
    }
    let mut columns: Vec<Vec<f64>> = vec![Vec::new(); names.len()];
    for (row, line) in lines.enumerate() {
        let fields: Vec<&str> = line.split(',').collect();
        if fields.len() != names.len() {
            return fail(format!(
                "CSV row {} has {} fields, the header {}{}",
                row + 1,
                fields.len(),
                names.len(),
                comment_hint(line)
            ));
        }
        for ((column, field), name) in columns.iter_mut().zip(fields).zip(&names) {
            if LABEL_COLUMNS.contains(&name.as_str()) {
                // An opaque label (any text), not used.
                column.push(f64::NAN);
                continue;
            }
            column.push(field.trim().parse::<f64>().map_err(|_| {
                Failure(format!(
                    "CSV row {}: '{}' in column '{name}' is not a number{}",
                    row + 1,
                    field.trim(),
                    comment_hint(line)
                ))
            })?);
        }
    }
    if columns[0].is_empty() {
        return fail("the CSV input has a header but no data rows");
    }
    let column = |name: &str| {
        names
            .iter()
            .position(|n| n == name)
            .map(|i| columns[i].clone())
    };
    let points = if let (Some(s), Some(t)) = (column("s"), column("t")) {
        let ignored: Vec<&str> = names
            .iter()
            .map(String::as_str)
            .filter(|name| !["s", "t", "u"].contains(name) && !RESERVED_COLUMNS.contains(name))
            .collect();
        if !ignored.is_empty() {
            eprintln!(
                "pp_hj: the CSV columns {} are ignored (invariants s, t and u are used)",
                ignored.join(", ")
            );
        }
        match column("u") {
            Some(u) => calculator.invariants_with_u(s, t, u)?,
            None => calculator.invariants(s, t)?,
        }
    } else {
        let momentum: Vec<usize> = (0..names.len())
            .filter(|&i| !RESERVED_COLUMNS.contains(&names[i].as_str()))
            .collect();
        if momentum.len() != 16 {
            return fail(format!(
                "the CSV input has neither columns s and t nor 16 momentum columns (found {} \
                 other than {}: {})",
                momentum.len(),
                RESERVED_COLUMNS.join(", "),
                momentum
                    .iter()
                    .map(|&i| names[i].as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
        }
        let n = columns[0].len();
        let mut flat = Vec::with_capacity(16 * n);
        for i in 0..n {
            for &c in &momentum {
                flat.push(columns[c][i]);
            }
        }
        calculator.momenta(&flat)?
    };
    Batch {
        points,
        alpha_s: column("alpha_s"),
        mu_r: column("mu_r"),
    }
    .check()
}

fn format_from(path: Option<&Path>, explicit: Option<FileFormat>) -> FileFormat {
    explicit.unwrap_or_else(
        || match path.and_then(|p| p.extension()).and_then(|e| e.to_str()) {
            Some(extension) if extension.eq_ignore_ascii_case("csv") => FileFormat::Csv,
            _ => FileFormat::Json,
        },
    )
}

/// A finite number, or `null` in JSON.
fn finite(x: f64) -> Value {
    if x.is_finite() { json!(x) } else { Value::Null }
}

fn eval(global: &Global, args: &EvalArgs) -> Outcome<()> {
    let quantities: Vec<NamedTerm> = args
        .terms
        .iter()
        .map(|t| NamedTerm::parse(t))
        .collect::<pp_hj::Result<_>>()?;
    let (mut builder, _) = global.builder(None)?;
    if args.grow_bank.is_some() {
        builder = builder.grow_bank(true);
    }
    let calculator = builder.build()?;
    let text = if args.input.as_os_str() == "-" {
        let mut text = String::new();
        std::io::stdin().read_to_string(&mut text)?;
        text
    } else {
        std::fs::read_to_string(&args.input)
            .map_err(|e| Failure(format!("cannot read {}: {e}", args.input.display())))?
    };
    let input_format = format_from(
        (args.input.as_os_str() != "-").then_some(args.input.as_path()),
        args.input_format,
    );
    let batch = match input_format {
        FileFormat::Json => read_json(&text, &calculator)?,
        FileFormat::Csv => read_csv(&text, &calculator)?,
    };
    if batch.mu_r.is_some() && batch.alpha_s.is_none() {
        return fail(
            "a mu_r column needs an alpha_s column: pp_hj does not run the strong coupling",
        );
    }
    let helicity = match &args.helicity {
        Some(text) => HelicitySelection::Configuration(parse_helicity(text)?),
        None => HelicitySelection::Summed,
    };
    let alpha_s = match &batch.alpha_s {
        Some(values) => AlphaS::PerPoint(values),
        None => AlphaS::Reference,
    };
    let start = std::time::Instant::now();
    let evaluation = calculator.evaluate_detailed(&quantities, &batch.points, alpha_s, helicity)?;
    let seconds = start.elapsed().as_secs_f64();
    if let Some(directory) = &args.grow_bank {
        std::fs::create_dir_all(directory)?;
        for (file, report) in calculator.append_grown(directory, "grown")? {
            eprintln!(
                "pp_hj: appended {} grown records to {} ({} in the file)",
                report.appended,
                file.path.display(),
                report.records_in_file
            );
        }
    }
    let keys: Vec<String> = quantities
        .iter()
        .map(|q| q.identifier().unwrap_or_else(|| q.name().to_string()))
        .collect();
    let helicity_label = match helicity {
        HelicitySelection::Summed => "summed".to_string(),
        HelicitySelection::Configuration(c) => c.to_string(),
    };
    let output_format = format_from(args.output.as_deref(), args.format);
    let rendered = match output_format {
        FileFormat::Json => {
            let terms: Vec<Value> = quantities
                .iter()
                .enumerate()
                .map(|(q, quantity)| {
                    json!({
                        "key": keys[q],
                        "name": quantity.name(),
                        "orders": quantity.orders(),
                        "values": evaluation.values[q].iter().map(|&x| finite(x)).collect::<Vec<_>>(),
                        "errors": evaluation.errors[q].iter().map(|&x| finite(x)).collect::<Vec<_>>(),
                        "relative_errors": evaluation.relative_errors[q].iter().map(|&x| finite(x)).collect::<Vec<_>>(),
                        "met": evaluation.term_met[q],
                    })
                })
                .collect();
            let mut document = json!({
                "points": evaluation.len(),
                "helicity": helicity_label,
                "precision_target": evaluation.precision_target,
                "units": "GeV^0",
                "terms": terms,
                "met": evaluation.met,
                "failures": evaluation.failures,
                "rerequested_points": evaluation.rerequested_points,
                "wall_seconds": seconds,
            });
            if let Some(values) = &batch.alpha_s {
                document["alpha_s"] = json!(values);
            }
            if let Some(values) = &batch.mu_r {
                document["mu_r"] = json!(values);
            }
            let mut text = serde_json::to_string_pretty(&document)
                .map_err(|e| Failure(format!("JSON: {e}")))?;
            text.push('\n');
            text
        }
        FileFormat::Csv => {
            let mut header = vec!["index".to_string()];
            if batch.alpha_s.is_some() {
                header.push("alpha_s".into());
            }
            if batch.mu_r.is_some() {
                header.push("mu_r".into());
            }
            for key in &keys {
                let key = key.replace(',', ";");
                header.push(key.clone());
                header.push(format!("{key}_error"));
                header.push(format!("{key}_met"));
            }
            header.push("met".into());
            header.push("failure".into());
            let mut text = header.join(",");
            text.push('\n');
            for i in 0..evaluation.len() {
                let mut row = vec![i.to_string()];
                if let Some(values) = &batch.alpha_s {
                    row.push(format!("{:e}", values[i]));
                }
                if let Some(values) = &batch.mu_r {
                    row.push(format!("{:e}", values[i]));
                }
                for q in 0..quantities.len() {
                    row.push(format!("{:e}", evaluation.values[q][i]));
                    row.push(format!("{:e}", evaluation.errors[q][i]));
                    row.push(evaluation.term_met[q][i].to_string());
                }
                row.push(evaluation.met[i].to_string());
                row.push(
                    evaluation.failures[i]
                        .as_deref()
                        .unwrap_or("")
                        .replace([',', '\n'], ";"),
                );
                text.push_str(&row.join(","));
                text.push('\n');
            }
            text
        }
    };
    let unmet = evaluation.met.iter().filter(|&&m| !m).count();
    if unmet > 0 {
        eprintln!(
            "pp_hj: {unmet} of {} points missed the precision target {:e} or failed (flagged in the output)",
            evaluation.len(),
            evaluation.precision_target
        );
    }
    match &args.output {
        Some(path) => std::fs::write(path, rendered)
            .map_err(|e| Failure(format!("cannot write {}: {e}", path.display()))),
        None => emit(&rendered),
    }
}

fn form_factors(global: &Global, args: &FormFactorArgs) -> Outcome<()> {
    let (builder, _) = global.builder(None)?;
    let calculator = builder.build()?;
    let points = match args.u {
        Some(u) => calculator.invariants_with_u(vec![args.s], vec![args.t], vec![u])?,
        None => calculator.invariants(vec![args.s], vec![args.t])?,
    };
    let contributions: Vec<Contribution> = match args.contribution {
        ContributionArg::Heft => vec![Contribution::Heft],
        ContributionArg::Top => vec![Contribution::TopLoop],
        ContributionArg::W => vec![Contribution::EwW],
        ContributionArg::Z => vec![Contribution::EwZ],
        ContributionArg::All => vec![
            Contribution::Heft,
            Contribution::TopLoop,
            Contribution::EwW,
            Contribution::EwZ,
        ],
    };
    let mut text = String::new();
    let mut document = Vec::new();
    for &contribution in &contributions {
        let evaluation = calculator.form_factors(contribution, &points, args.tolerance)?;
        if let Some(failure) = &evaluation.failures[0] {
            return fail(failure.clone());
        }
        let values = evaluation.values[0];
        if args.json {
            document.push(json!({
                "contribution": format!("{contribution:?}"),
                "re": values.iter().map(|v| v.re).collect::<Vec<_>>(),
                "im": values.iter().map(|v| v.im).collect::<Vec<_>>(),
                "relative_error": evaluation.relative_errors[0],
                "tolerance": evaluation.tolerance,
                // With a snapping convention: a bound on the change from the snapped
                // point (the target) to the requested masses, for information.
                "snapping_shift": evaluation.snapping_shifts[0],
            }));
        } else if args.old_layout {
            if contributions.len() > 1 {
                text.push_str(&format!("*** {contribution:?} ***\n"));
            }
            text.push_str("START_OUTPUT_STREAM\n");
            for value in &values {
                text.push_str(&format!("{:e}\n", value.re));
            }
            for value in &values {
                text.push_str(&format!("{:e}\n", value.im));
            }
            text.push_str("END_OUTPUT_STREAM\n");
        } else {
            text.push_str(&format!(
                "{contribution:?}: relative error {:.2e} (tolerance {:.2e})",
                evaluation.relative_errors[0], evaluation.tolerance
            ));
            let shift = evaluation.snapping_shifts[0];
            if shift > 0.0 {
                text.push_str(&format!(
                    "; snapped mass ratio: the requested masses differ by at most {shift:.2e} \
                     (not in the error)"
                ));
            }
            text.push('\n');
            for (i, value) in values.iter().enumerate() {
                text.push_str(&format!(
                    "  F{} = {:+.17e} {:+.17e} i\n",
                    i + 1,
                    value.re,
                    value.im
                ));
            }
        }
    }
    if args.json {
        let point = json!({"s": args.s, "t": args.t, "u": args.u.unwrap_or(calculator.parameters().mh2() - args.s - args.t)});
        text = serde_json::to_string_pretty(&json!({"point": point, "form_factors": document}))
            .map_err(|e| Failure(format!("JSON: {e}")))?;
        text.push('\n');
    }
    emit(&text)
}

fn terms() -> Outcome<()> {
    let mut text = format!(
        "{:<20} {:<14} {}\n",
        "name", "identifier", "old coupling orders"
    );
    for quantity in NamedTerm::standard() {
        text.push_str(&format!(
            "{:<20} {:<14} {}\n",
            quantity.name(),
            quantity.identifier().unwrap_or_default(),
            quantity.orders().unwrap_or_default()
        ));
    }
    emit(&text)
}

fn licence() -> Outcome<()> {
    let status = licence_status();
    emit(&format!(
        "licensed: {}\nelectroweak threads: {}\n{}\n",
        status.licensed,
        status
            .max_threads
            .map_or("any number".to_string(), |n| n.to_string()),
        status.summary
    ))
}

fn bank(global: &Global) -> Outcome<()> {
    let (builder, _) = global.builder(None)?;
    let calculator = builder.build()?;
    let mut text = String::from("sources:\n");
    for source in calculator.bank_sources()? {
        text.push_str(&format!(
            "  {} ({:?}): {} records, {} added\n",
            source.path.display(),
            source.family,
            source.records_in_file,
            source.added
        ));
    }
    text.push_str("records:\n");
    for stats in calculator.bank_statistics()? {
        let digits: BTreeMap<u32, usize> = stats.by_verified_digits.clone();
        text.push_str(&format!(
            "  {:?}: {} records; by verified digits {:?}\n",
            stats.family, stats.records, digits
        ));
    }
    emit(&text)
}

fn run(cli: &Cli) -> Outcome<()> {
    match &cli.command {
        Command::Check(args) => check(&cli.global, args),
        Command::Eval(args) => eval(&cli.global, args),
        Command::FormFactors(args) => form_factors(&cli.global, args),
        Command::Terms => terms(),
        Command::Licence => licence(),
        Command::Bank => bank(&cli.global),
    }
}

fn main() -> ExitCode {
    // Without a licence Symbolica prints a banner on standard output, which would corrupt
    // the JSON and CSV output; it is hidden, and the same information goes to standard
    // error below. The variable is set first thing: asking Symbolica for the licence
    // state starts a thread that contacts its licence server (and may read the
    // environment), so nothing may run before this point.
    let banner_hidden_by_user = std::env::var_os("SYMBOLICA_HIDE_BANNER").is_some();
    if !banner_hidden_by_user {
        // SAFETY: this is the first statement of main: neither the Rust runtime nor any
        // library has started another thread yet, so nothing reads the environment
        // concurrently.
        unsafe { std::env::set_var("SYMBOLICA_HIDE_BANNER", "1") };
    }
    let cli = Cli::parse();
    if !banner_hidden_by_user && !pp_hj::symbolic_guard::is_licensed() {
        eprintln!(
            "pp_hj: Symbolica runs unlicensed: one thread per user may use it at a time, \
             across all processes (the electroweak engine uses one thread, and a second \
             pp_hj process of the same user started meanwhile fails, so parallel jobs need \
             a licence). A licence is free for one core; request one, or a trial licence \
             for multicore use, at {} and set SYMBOLICA_LICENSE.",
            pp_hj::calculator::SYMBOLICA_WEBSITE
        );
    }
    match run(&cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(Failure(message)) => {
            eprintln!("pp_hj: error: {message}");
            ExitCode::FAILURE
        }
    }
}
