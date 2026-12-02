//! `pp_hj`: command-line interface of the pp_hj matrix elements.
//!
//! ```text
//! pp_hj check                                     # the old MadGraph standalone check output
//! pp_hj check --process "g g > H g GGGHQCD^2==2"  # another coupling-order selection
//! pp_hj eval points.json --term heft2 --term top2 --output values.csv
//! pp_hj --precision 1e-7 eval points.csv --term ew_heft  # another precision target
//! pp_hj form-factors --s 1e6 --t -2.95745822106593405e5 --contribution w --old-layout
//! pp_hj terms | pp_hj licence | pp_hj bank
//! pp_hj grids fetch                               # install the official grid
//! pp_hj grids status | pp_hj grids verify
//! pp_hj eval points.json --term ew_heft --grow-grid   # grow the grid during the run
//! pp_hj grids pack --output my-grid.tar.zst        # share the grown grid
//! pp_hj eval points.json --process "d g > h d" --term top2 --term "2Re(top HEFT*)"   # QCD
//! pp_hj --qcd-output laurent:1 eval points.json --process "d d~ > h g" --term qcd1l2
//! pp_hj qcd-form-factors --process "g d > h d" --s 1e6 --t -2.9575e5 --contribution bottom --eps-order 2
//! pp_hj qcd-check                                 # the QCD plugin's validation numbers
//! pp_hj --qcd-bank data/cache/qcd --qcd-output remainder eval nodes.json --process "d g > h d" --term "2Re(qcd2l qcd1l*)"
//! ```
//!
//! Every command starts from the one default parameter set of pp_hj: `MH = 125`,
//! `MT = ymt = 125 sqrt(23/12)` and `MB = ymb = 4.2` (the masses of the QCD boundary grid),
//! `aEWM1 = 132.2319487142026` (`MW = 80.385`), `Gf = 1.16639e-5`, `MZ = 91.1876`,
//! `aS = 0.118`. A `--param-card` replaces what the card sets, and each input option
//! (`--MH`, `--MT`, `--ymt`, `--MB`, `--ymb`, ...) then replaces that input only;
//! `--electroweak-reference` starts from the old electroweak code's masses (`MH = 125.09`,
//! `MT = ymt = 173`) instead. `eval` echoes the inputs it used.
//!
//! The QCD pieces (`top`, `bottom` and the two-loop `ytqcd`, ... of [`pp_hj::qcd`], in
//! development) also take `--nf`, `--qcd-mu-r`, `--qcd-mu-m`, `--mass-scheme`,
//! `--yukawa-scheme` (and per quark `--bottom-mass-scheme`, `--bottom-yukawa-scheme`) and
//! `--qcd-output` (the plugin's amplitude orders, the Laurent
//! coefficients of the squared terms, or the IR-subtracted finite remainder); a card's
//! `MU_R` (`Block LOOP`) and `PPHJ_nf` (`Block PPHJ`) set the defaults of `--qcd-mu-r` and
//! `--nf`, and a `mu_r` column of `eval` gives the scale point by point. The two-loop pieces
//! (and the one-loop `g g > H g` beyond `eps^0`) come from the master integrals of the QCD
//! boundary grid: bank nodes, or transports from the nearest record (RustFlow's single-pass
//! kernel, about half a second per two-loop transport in the bulk of the grid;
//! `--qcd-transport general` selects RustFlow's general route, minutes per transport, for
//! validation); `pp_hj grids fetch` installs the grid, `--qcd-bank` adds banks
//! (searched first), `--qcd-region` decides about points outside the grid's range (`nodes`:
//! bank nodes only), and `--qcd-transport-charts`, `--qcd-transport-seconds` set the budget
//! of every transport (a point whose transport uses it up fails with a budget error; the
//! kernel's default lets every transport of the grid's range and of its surroundings
//! through, with room for a repetition at more digits).
//!
//! Run `pp_hj help <command>` for the options. Errors go to standard error with exit
//! status 1; a closed output pipe ends the program with status 0. Input is checked before
//! anything is evaluated: momenta, the lengths of the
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
use pp_hj::ggh::{EpsOrder, EwLoops, GgHHelicity};
use pp_hj::matrix_element::{AlphaS, HelicitySelection};
use pp_hj::params::{SmInputs, decimal};
use pp_hj::qcd::{QcdOptions, QcdOutput, RenormalisationScale, Scheme, Subprocess};
use pp_hj::tensor::HelicityConfiguration;
use pp_hj::{Contribution, Error};

/// The default selection of `pp_hj check`: example f) of the old instructions.
const DEFAULT_PROCESS: &str = "g g > H g GGGHEFT^2==1 GGGHEW^2==1 QCD^2==6";

#[derive(Parser)]
#[command(
    name = "pp_hj",
    version,
    about = "Squared matrix elements of p p > H j and g g > H: HEFT, finite-top one loop and \
             two-loop mixed QCD-EW for g g > H g and g g > H; the one- and two-loop QCD pieces \
             with exact top and bottom masses for every p p > H j subprocess",
    long_about = None
)]
struct Cli {
    #[command(flatten)]
    global: Global,
    #[command(subcommand)]
    command: Command,
}

#[derive(Args)]
#[command(next_help_heading = "Physics and engine options (every command)")]
struct Global {
    /// Read aEWM1, Gf, aS, MT, MZ, MH, ymt, MB and ymb from a MadGraph param_card.dat
    /// (inputs it lacks keep their defaults), and MU_R and PPHJ_nf as the defaults of
    /// --qcd-mu-r and --nf
    #[arg(long, global = true, value_name = "PATH")]
    param_card: Option<PathBuf>,
    /// Start from the masses of the old electroweak code and of the shipped electroweak
    /// bank, MH = 125.09 and MT = ymt = 173, instead of the defaults (a card and the input
    /// options apply on top)
    #[arg(long, global = true)]
    electroweak_reference: bool,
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
    /// Higgs mass in GeV [default: 125]
    #[arg(
        long = "MH",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    mh: Option<String>,
    /// Top mass in the loop in GeV [default: 125 sqrt(23/12) = 173.05466...]
    #[arg(
        long = "MT",
        global = true,
        value_name = "DECIMAL",
        allow_hyphen_values = true
    )]
    mt: Option<String>,
    /// Top Yukawa mass in GeV [default: 125 sqrt(23/12) = 173.05466...]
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
    /// Bottom-quark mass MB of the QCD pieces in GeV; 0: no bottom loop [default: 4.2]
    #[arg(long = "MB", global = true, value_name = "DECIMAL", allow_hyphen_values = true)]
    mb: Option<String>,
    /// Bottom Yukawa mass ymb of the QCD pieces in GeV; 0: no bottom Yukawa coupling
    /// [default: 4.2]
    #[arg(long = "ymb", global = true, value_name = "DECIMAL", allow_hyphen_values = true)]
    ymb: Option<String>,
    /// QCD: number of light flavours [default: the card's PPHJ_nf, else 5]
    #[arg(long, global = true, value_name = "N")]
    nf: Option<u8>,
    /// QCD: renormalisation scale in GeV [default: the card's MU_R, else MH]; an eval
    /// input with a mu_r column sets it point by point instead
    #[arg(long, global = true, value_name = "GEV", allow_hyphen_values = true)]
    qcd_mu_r: Option<f64>,
    /// QCD: scale of the MSbar masses and Yukawa couplings in GeV [default: the
    /// renormalisation scale]; a separate value costs one more evaluation of ytqcd and ybqcd
    #[arg(long, global = true, value_name = "GEV", allow_hyphen_values = true)]
    qcd_mu_m: Option<f64>,
    /// QCD: scheme of the heavy-quark masses, msbar (default) or on-shell
    #[arg(long, global = true, value_name = "SCHEME")]
    mass_scheme: Option<String>,
    /// QCD: scheme of the Yukawa couplings, msbar (default) or on-shell
    #[arg(long, global = true, value_name = "SCHEME")]
    yukawa_scheme: Option<String>,
    /// QCD: scheme of the bottom mass when it differs from --mass-scheme (e.g. top on
    /// shell, bottom msbar)
    #[arg(long, global = true, value_name = "SCHEME")]
    bottom_mass_scheme: Option<String>,
    /// QCD: scheme of the bottom Yukawa coupling when it differs from --yukawa-scheme
    #[arg(long, global = true, value_name = "SCHEME")]
    bottom_yukawa_scheme: Option<String>,
    /// QCD output: orders[:a,b] (the plugin's eps orders of the one- and two-loop
    /// amplitudes, renormalised and not IR-subtracted; default orders:0,0), laurent:k
    /// (eps^k of the squared terms) or remainder (the Catani-subtracted finite remainder)
    #[arg(long, global = true, value_name = "MODE")]
    qcd_output: Option<String>,
    /// QCD: bank of the QCD master integrals (a qcd-*.pphj file or a directory of them;
    /// repeatable), searched before the grid's qcd/ (where `pp_hj grids fetch` installs
    /// it) and the shipped subset: the two-loop pieces, and g g > H g
    /// at one loop beyond eps^0, at its nodes without a transport, elsewhere transported
    /// from its records
    #[arg(long = "qcd-bank", global = true, value_name = "PATH")]
    qcd_banks: Vec<PathBuf>,
    /// QCD: points outside the grid's range (sqrt(s) 129..30099 GeV at MH = 125,
    /// z = 0.005..0.995): anywhere (default: transport from the nearest admissible record),
    /// grid (refuse them) or nodes (bank nodes only, no transport)
    #[arg(long, global = true, value_name = "POLICY")]
    qcd_region: Option<String>,
    /// QCD: the transport of the master integrals: kernel (default: RustFlow's single-pass
    /// kernel, about half a second per two-loop transport in the bulk of the grid) or
    /// general (RustFlow's general route, minutes per transport; for validation)
    #[arg(long, global = true, value_name = "TRANSPORT")]
    qcd_transport: Option<String>,
    /// QCD: the most Taylor charts one two-loop master transport may build (deterministic;
    /// one-loop transports may build ten times as many; a two-loop kernel transport builds
    /// 1-21, about 0.3-0.7 s each, a general-route one 1-13 in the bulk of the grid, about a
    /// minute of one core each) [default: 64 with the kernel, 20 on the general route]; a
    /// transport that uses it up fails for its point with a budget error
    #[arg(long, global = true, value_name = "CHARTS")]
    qcd_transport_charts: Option<usize>,
    /// QCD: wall-clock cap of one master transport in seconds (a safety net behind
    /// --qcd-transport-charts; `inf`: none) [default: 600 with the kernel, 3600 on the
    /// general route]
    #[arg(long, global = true, value_name = "SECONDS")]
    qcd_transport_seconds: Option<f64>,
    /// Relative precision target on every quantity [default: 1e-5]
    #[arg(long, global = true, value_name = "TARGET", allow_hyphen_values = true)]
    precision: Option<f64>,
    /// Number of threads
    #[arg(long, global = true, default_value_t = 1)]
    threads: usize,
    /// Additional bank file or directory of *.pphj files (repeatable); searched before the
    /// grid ($PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids, and its grown/ layer) and the
    /// shipped bank
    #[arg(long = "bank", global = true, value_name = "PATH")]
    banks: Vec<PathBuf>,
    /// Use only the --bank paths (not the grid, its grown layer and the shipped bank)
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
    /// Deterministic work budget of every electroweak point, in kernel-chart units
    /// (about 10 ms of one core each) [default: 15000]: counted from what the transports
    /// do, so results do not depend on the machine's load; a point that uses it up
    /// returns its best value, flagged when it misses the target. Below 46 only points
    /// stored in the bank are served (a transport needs one chart at the MPFR price)
    #[arg(long, global = true, value_name = "UNITS")]
    work_budget: Option<u64>,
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
    /// Show whether Symbolica runs licensed, and the licence of pp_hj's code and data (0BSD)
    Licence,
    /// Show the point bank: sources and record counts
    Bank,
    /// Print the form factors of a QCD piece for a subprocess at one point
    QcdFormFactors(QcdFormFactorArgs),
    /// Print the QCD plugin's validation numbers next to pp_hj's (the two-loop rows
    /// transport the master integrals to the validation card's top mass, off the grid: a
    /// few seconds with the kernel, several minutes on RustFlow's general route); exits
    /// with status 1 after the table when a row could not be computed
    QcdCheck,
    /// The grid: `pp_hj grids fetch` installs the official grid; status, verify, pack (to
    /// share a grown grid) and install (an archive downloaded by hand or shared)
    Grids {
        #[command(subcommand)]
        command: GridsCommand,
    },
}

#[derive(Args)]
struct QcdFormFactorArgs {
    /// The subprocess, e.g. "d g > h d" (MadGraph order; t = (p1 - p4)^2)
    #[arg(long, default_value = "g g > h g")]
    process: String,
    /// s = (p1 + p2)^2 in GeV^2
    #[arg(long, allow_hyphen_values = true)]
    s: f64,
    /// t = (p1 - p4)^2 in GeV^2
    #[arg(long, allow_hyphen_values = true)]
    t: f64,
    /// u = (p2 - p4)^2 in GeV^2 [default: MH^2 - s - t]; give it next to a collinear edge,
    /// where MH^2 - s - t loses digits (as for eval and form-factors)
    #[arg(long, allow_hyphen_values = true)]
    u: Option<f64>,
    /// The QCD piece: top, bottom, ytqcd, ytmt, ytmb, ybqcd, ybmb, ybmt or heft
    #[arg(long, default_value = "top")]
    contribution: String,
    /// The order in eps (0..2 at one loop, -2..0 at two loops)
    #[arg(long, default_value_t = 0, allow_hyphen_values = true)]
    eps_order: i8,
    /// Print the finite remainder of the amplitude (Catani-subtracted, eps -> 0) instead of
    /// one order
    #[arg(long, conflicts_with = "eps_order")]
    remainder: bool,
    /// Print the form factors as the old plugin returned them (its tensor basis, Yukawa
    /// coupling and overall factor included) instead of pp_hj's normalisation
    #[arg(long)]
    plugin: bool,
}

#[derive(Args)]
struct CheckArgs {
    /// The old generate command or its coupling orders, e.g.
    /// "g g > H g GGGHQCD^2==2" or "g g > H GGHEFT^2==1 GGHEW^2==1 QCD^2==6"
    #[arg(long, default_value = DEFAULT_PROCESS)]
    process: String,
    /// One helicity configuration (index 0..7 in MadGraph order, or a pattern such as
    /// "+-+" for l1 l2 l4; for g g > H index 0..3 or two signs such as "++" for l1 l2), or
    /// "all" for each of them
    #[arg(long, value_name = "SELECTION")]
    helicity: Option<String>,
    /// Another g g > H g point: 16 comma-separated numbers (p1, p2, pH, pg; E, px, py,
    /// pz each)
    #[arg(long, value_name = "MOMENTA", allow_hyphen_values = true)]
    point: Option<String>,
    /// g g > H: renormalisation scale (default MH; the old constants need MU_R = MH)
    #[arg(long, value_name = "GEV", allow_hyphen_values = true)]
    mu_r: Option<f64>,
    /// g g > H: eps_order_HEFT (0, -1 or -2) [default: the card's, else 0]
    #[arg(long, allow_hyphen_values = true)]
    eps_order: Option<i32>,
    /// g g > H: n_loops_EW (2, 3 or 99) [default: the card's, else 99]
    #[arg(long)]
    ew_loops: Option<u32>,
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
    /// in MadGraph order; optional columns alpha_s and mu_r (the renormalisation scale of
    /// the QCD pieces per point; needs alpha_s), and labels index and id (any text,
    /// ignored); lines starting with # before the header are comments, after it every line
    /// is a row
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
    /// Output format [default: from the output extension, else JSON]. Both carry the
    /// inputs used: JSON as "inputs", CSV as a first line starting with '#' (pandas:
    /// comment='#')
    #[arg(long, value_enum)]
    format: Option<FileFormat>,
    /// One helicity configuration (index 0..7 or a pattern such as "+-+")
    #[arg(long, value_name = "SELECTION")]
    helicity: Option<String>,
    /// Grow the grid during the run: useful transported results of both engines are kept
    /// and written into the grid's grown layer (<grid>/grown, or --grown-dir) at the end;
    /// `pp_hj grids pack` packs the grown grid to share it
    #[arg(long)]
    grow_grid: bool,
    /// The grown layer to write to (with --grow-grid) and to read in addition to the
    /// grid's own
    #[arg(long, value_name = "DIR")]
    grown_dir: Option<PathBuf>,
    /// The same as --grow-grid --grown-dir DIR (the electroweak records go to
    /// DIR/grown_planar.pphj and DIR/grown_nonplanar.pphj, the QCD records to DIR/qcd/)
    #[arg(long, value_name = "DIR", conflicts_with_all = ["grow_grid", "grown_dir"])]
    grow_bank: Option<PathBuf>,
    /// The partonic subprocess, e.g. "d g > h d" or "g u~ > h u~" (MadGraph order; the
    /// invariants are s = (p1 + p2)^2, t = (p1 - p4)^2 for every subprocess)
    #[arg(long, default_value = "g g > h g")]
    process: String,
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
    /// The QCD options of the global flags; a param_card's `MU_R` and `PPHJ_nf` are the
    /// defaults of `--qcd-mu-r` and `--nf`.
    fn qcd_options(&self, card: Option<&madgraph::ParamCard>) -> Outcome<QcdOptions> {
        let mut options = QcdOptions::default();
        if let Some(nf) = self.nf.or(card.and_then(|c| c.nf)) {
            options.nf = nf;
        }
        options.mu_r = self.qcd_mu_r.or(card.and_then(|c| c.mu_r));
        options.mu_m = self.qcd_mu_m;
        if let Some(text) = &self.mass_scheme {
            options.mass_scheme = Scheme::parse(text)?;
        }
        if let Some(text) = &self.yukawa_scheme {
            options.yukawa_scheme = Scheme::parse(text)?;
        }
        if let Some(text) = &self.bottom_mass_scheme {
            options.bottom_mass_scheme = Some(Scheme::parse(text)?);
        }
        if let Some(text) = &self.bottom_yukawa_scheme {
            options.bottom_yukawa_scheme = Some(Scheme::parse(text)?);
        }
        if let Some(text) = &self.qcd_output {
            options.output = QcdOutput::parse(text)?;
        }
        options.validate()?;
        Ok(options)
    }

    /// The inputs: the pp_hj defaults ([`SmInputs::pp_hj_default`]), or with
    /// `--electroweak-reference` [`SmInputs::electroweak_reference`], then the card and the
    /// input options.
    fn inputs(&self) -> Outcome<(SmInputs, Option<madgraph::ParamCard>)> {
        self.inputs_from(if self.electroweak_reference {
            SmInputs::electroweak_reference()
        } else {
            SmInputs::pp_hj_default()
        })
    }

    /// The inputs on top of `base`: the param_card's values, then each input option.
    fn inputs_from(&self, base: SmInputs) -> Outcome<(SmInputs, Option<madgraph::ParamCard>)> {
        let mut inputs = base;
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
            (&self.mb, &mut inputs.mb),
            (&self.ymb, &mut inputs.ymb),
        ];
        for (text, slot) in overrides {
            if let Some(text) = text {
                *slot = decimal(text)?;
            }
        }
        Ok((inputs, card))
    }

    fn builder(&self) -> Outcome<(CalculatorBuilder, Option<madgraph::ParamCard>)> {
        let (inputs, card) = self.inputs()?;
        self.builder_with(inputs, card)
    }

    fn builder_with(
        &self,
        inputs: SmInputs,
        card: Option<madgraph::ParamCard>,
    ) -> Outcome<(CalculatorBuilder, Option<madgraph::ParamCard>)> {
        let mut builder = Calculator::builder()
            .inputs(inputs)
            .qcd_options(self.qcd_options(card.as_ref())?)
            .threads(self.threads)
            .default_banks(!self.no_default_banks);
        if let Some(target) = self.precision {
            builder = builder.precision_target(target);
        }
        for path in &self.banks {
            builder = builder.bank(path.clone());
        }
        for path in &self.qcd_banks {
            builder = builder.qcd_bank(path.clone());
        }
        if let Some(text) = &self.qcd_region {
            builder = builder.qcd_region(pp_hj::masters::engine::RegionPolicy::parse(text)?);
        }
        if let Some(text) = &self.qcd_transport {
            builder = builder.qcd_transport(pp_hj::masters::engine::QcdTransport::parse(text)?);
        }
        if self.qcd_transport_charts.is_some() || self.qcd_transport_seconds.is_some() {
            let mut budget = builder.qcd_transport_budget_or_default();
            if let Some(charts) = self.qcd_transport_charts {
                budget.charts = charts;
            }
            if let Some(seconds) = self.qcd_transport_seconds {
                budget.seconds = seconds;
            }
            builder = builder.qcd_transport_budget(budget);
        }
        if let Some(tolerance) = self.momentum_tolerance {
            builder = builder.momentum_tolerance(tolerance);
        }
        if let Some(units) = self.work_budget {
            builder = builder.work_budget(units);
        }
        Ok((builder, card))
    }
}

/// The inputs a calculator used, for the output of `eval` (the binary64 values the
/// calculator evaluates with) and the QCD options under the names of their options, each
/// a valid input: `mu_r` is left out for a per-point scale (the output carries the
/// `mu_r` column), `mu_m` when it follows `mu_r`.
fn inputs_document(calculator: &Calculator, per_point_mu_r: bool) -> Value {
    let parameters = calculator.parameters();
    let inputs = parameters.inputs();
    let text = |value: &pp_hj::symbolica::domains::rational::Rational| -> Value {
        json!(value.to_f64())
    };
    let qcd = calculator.qcd_options();
    let mut qcd_document = json!({ "nf": qcd.nf });
    if !per_point_mu_r {
        qcd_document["mu_r"] = json!(qcd.mu_r_or(parameters.mh()));
    }
    if let Some(mu) = qcd.mu_m {
        qcd_document["mu_m"] = json!(mu);
    }
    for (name, scheme) in qcd.scheme_entries() {
        qcd_document[name] = json!(scheme);
    }
    qcd_document["output"] = json!(qcd.output.label());
    json!({
        "aEWM1": text(&inputs.aewm1),
        "Gf": text(&inputs.gf),
        "MZ": text(&inputs.mz),
        "MW": parameters.mw(),
        "MH": text(&inputs.mh),
        "MT": text(&inputs.mt),
        "ymt": text(&inputs.ymt),
        "MB": text(&inputs.mb),
        "ymb": text(&inputs.ymb),
        "aS": text(&inputs.alpha_s),
        "qcd": qcd_document,
    })
}

/// [`inputs_document`] on one line: `name=value` pairs.
fn inputs_line(document: &Value) -> String {
    let mut parts = Vec::new();
    if let Some(object) = document.as_object() {
        for (key, value) in object {
            match value {
                Value::Object(inner) => {
                    for (k, v) in inner {
                        parts.push(format!("{key}.{k}={}", v.to_string().trim_matches('"')));
                    }
                }
                other => parts.push(format!("{key}={other}")),
            }
        }
    }
    parts.join(" ")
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
    let (builder, card) = global.builder()?;
    let calculator = builder.build()?;
    let mh = calculator.parameters().mh();
    match process {
        Process::GgH => {
            if args.point.is_some() {
                return fail("--point applies to g g > H g only");
            }
            // An option given on the command line wins over the card, as for every other
            // input; the card's value wins over the default.
            let options = GgHOptions {
                mu_r: args.mu_r.or(card.as_ref().and_then(|c| c.mu_r)),
                eps_order: eps_order(
                    args.eps_order
                        .or(card.as_ref().and_then(|c| c.eps_order_heft).map(|o| o.round() as i32))
                        .unwrap_or(0),
                )?,
                ew_loops: ew_loops(
                    args.ew_loops
                        .or(card.as_ref().and_then(|c| c.n_loops_ew).map(|l| l.round() as u32))
                        .unwrap_or(99),
                )?,
                alpha_s: None,
            };
            // The gluon helicities: summed, one configuration or each of the four.
            let selections: Vec<Option<GgHHelicity>> = match args.helicity.as_deref() {
                None => vec![None],
                Some("all") => GgHHelicity::ALL.into_iter().map(Some).collect(),
                Some(text) => vec![Some(GgHHelicity::parse(text)?)],
            };
            let chosen: Vec<(usize, usize)> = listing
                .entries
                .iter()
                .filter(|entry| entry.chosen)
                .flat_map(|entry| entry.pairs.iter().copied())
                .collect();
            let mut text = momentum_table(&check_point_ggh(mh));
            let mut sums = vec![0.0; listing.entries.len()];
            for helicity in &selections {
                if let Some(h) = helicity {
                    text.push_str(&format!(
                        " Helicity configuration {h} (index {}, l1 l2 = {} {})\n",
                        h.index(),
                        h.l1(),
                        h.l2()
                    ));
                }
                let mut total = 0.0;
                for (index, entry) in listing.entries.iter().enumerate() {
                    let value = calculator.ggh_pairs_detailed(&entry.pairs, &options, *helicity)?.value;
                    sums[index] += value;
                    if entry.chosen {
                        total += value;
                    }
                    text.push_str(&matrix_element_line(index + 1, &entry.label, value));
                    text.push('\n');
                }
                text.push_str(&total_lines(total, process.external()));
                // The error estimate of the total (rounding of the closed forms).
                let estimate = calculator.ggh_pairs_detailed(&chosen, &options, *helicity)?;
                text.push_str(&format!(
                    " Estimated error of the total = {:.2e} GeV^2 (relative {:.2e}; precision target {:e} {})\n",
                    estimate.error,
                    estimate.relative_error,
                    estimate.precision_target,
                    if estimate.met { "met" } else { "missed" }
                ));
                text.push_str(" -----------------------------\n");
                if !estimate.met {
                    eprintln!(
                        "pp_hj: the precision target {:e} was not met (estimated relative error: {:.2e})",
                        estimate.precision_target, estimate.relative_error
                    );
                }
            }
            if selections.len() == 4 {
                text.push_str(" Sum over the four helicity configurations:\n");
                for (index, entry) in listing.entries.iter().enumerate() {
                    text.push_str(&matrix_element_line(index + 1, &entry.label, sums[index]));
                    text.push('\n');
                }
            }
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
            // Validate the point (on-shell gluons, pH^2 = mH^2, momentum conservation,
            // physical invariants) before anything is evaluated.
            let mh2 = calculator.parameters().mh2();
            point
                .checked_mandelstam(&mh2, &calculator.momentum_tolerance())
                .map_err(|error| Failure(format!("--point: {error}")))?;
            // The momenta are converted with cancellation-free products.
            let points = calculator.momenta(&point.momenta.concat())?;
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
    let subprocess = Subprocess::parse(&args.process)?;
    let (mut builder, _) = global.builder()?;
    if let Some(directory) = args.grow_bank.as_ref().or(args.grown_dir.as_ref()) {
        builder = builder.grown_dir(directory);
    }
    if args.grow_grid || args.grow_bank.is_some() {
        builder = builder.grow_grid(true);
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
    if batch.mu_r.is_some() && global.qcd_mu_r.is_some() {
        return fail(
            "the input has a mu_r column and --qcd-mu-r is given: the column sets the \
             renormalisation scale of the QCD pieces point by point, so give one or the other",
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
    // The mu_r column sets the scale of the QCD pieces point by point (the other
    // contributions depend on it only through the given alpha_s).
    let mu_r = match &batch.mu_r {
        Some(values) => RenormalisationScale::PerPoint(values),
        None => RenormalisationScale::Reference,
    };
    let start = std::time::Instant::now();
    // Ctrl-C stops the evaluation cleanly (the grown records are written as it returns)
    let monitor = pp_hj::progress::Monitor::new();
    let evaluation = interruptible(&monitor, || {
        calculator.evaluate_subprocess_detailed(subprocess, &quantities, &batch.points, alpha_s, mu_r, helicity)
    });
    let evaluation = match evaluation {
        Err(Error::Cancelled(_)) => {
            if calculator.grows_grid() {
                eprintln!("pp_hj: interrupted; the records grown so far were written to the grid");
            } else {
                eprintln!("pp_hj: interrupted");
            }
            std::process::exit(130);
        }
        other => other?,
    };
    let seconds = start.elapsed().as_secs_f64();
    if calculator.grows_grid() {
        // written at the end of the evaluation already; this writes anything left
        let saved = calculator.save_grid()?;
        let layer = calculator.growth_layer().map(|p| p.display().to_string()).unwrap_or_default();
        // the electroweak bank only if this run loaded it (a pure QCD run does not)
        let electroweak = if calculator.bank_ready() { calculator.grown_records().map(|[p, n]| p + n).unwrap_or(0) } else { 0 };
        match &saved.growth {
            Some(growth) => eprintln!(
                "pp_hj: grew the grid in {layer}: {} QCD records ({} two-loop transports kept of {}; {} near a record, \
                 {} next to a singular locus, {} below the grid's accuracy) and {electroweak} electroweak records",
                growth.written,
                growth.kept,
                growth.offered - growth.one_loop - growth.other_mass,
                growth.short,
                growth.near_locus,
                growth.inaccurate
            ),
            None => eprintln!("pp_hj: grew the grid in {layer}: {electroweak} electroweak records"),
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
    let inputs = inputs_document(&calculator, batch.mu_r.is_some());
    // The coupling orders are those of the g g > H g plugin; a quark subprocess has none.
    let orders = |quantity: &NamedTerm| {
        if subprocess.has_quarks() {
            None
        } else {
            quantity.orders()
        }
    };
    let rendered = match output_format {
        FileFormat::Json => {
            let terms: Vec<Value> = quantities
                .iter()
                .enumerate()
                .map(|(q, quantity)| {
                    json!({
                        "key": keys[q],
                        "name": quantity.name(),
                        "orders": orders(quantity),
                        "values": evaluation.values[q].iter().map(|&x| finite(x)).collect::<Vec<_>>(),
                        "errors": evaluation.errors[q].iter().map(|&x| finite(x)).collect::<Vec<_>>(),
                        "relative_errors": evaluation.relative_errors[q].iter().map(|&x| finite(x)).collect::<Vec<_>>(),
                        "met": evaluation.term_met[q],
                    })
                })
                .collect();
            let mut document = json!({
                "points": evaluation.len(),
                "process": subprocess.label(),
                "inputs": inputs,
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
            // The inputs as a comment line before the header (pp_hj's own CSV reader and
            // most others skip it).
            let mut text = format!("# pp_hj {} inputs: {}\n", subprocess.label(), inputs_line(&inputs));
            text.push_str(&header.join(","));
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
    let (builder, _) = global.builder()?;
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
        // the u that was evaluated: the supplied one, else the exact completion of s and t
        let point = json!({"s": args.s, "t": args.t, "u": calculator.kinematics(&points)?.u[0]});
        text = serde_json::to_string_pretty(&json!({"point": point, "form_factors": document}))
            .map_err(|e| Failure(format!("JSON: {e}")))?;
        text.push('\n');
    }
    emit(&text)
}

/// The works to cite, printed by `pp_hj licence` after the licence lines (DOCUMENTATION.md,
/// "Licence, acknowledgements and citation").
const CITATIONS: &str = concat!(
    "please cite:\n",
    "  higgsew (g g > H g and g g > H: HEFT, the top loop, the electroweak amplitudes and ",
    "point banks): M. Becchetti, R. Bonciani, V. Del Duca, V. Hirschi, F. Moriello and ",
    "A. Schweitzer, Phys. Rev. D 103 (2021) 054037, arXiv:2010.09451\n",
    "  the electroweak g g > H constants: M. Bonetti, K. Melnikov and L. Tancredi, ",
    "Phys. Rev. D 97 (2018) 034004, arXiv:1711.11113, and Phys. Rev. D 97 (2018) 056017, ",
    "arXiv:1801.10403\n",
    "  linlo_pp_hj (the QCD amplitudes with exact top and bottom masses): R. Bonciani, ",
    "V. Del Duca, H. Frellesvig, M. Hidding, V. Hirschi, F. Moriello, G. Salvatori, ",
    "G. Somogyi and F. Tramontano, arXiv:2206.10490, and its boundary conditions, ",
    "V. Hirschi, LINLO_pp_hj_boundary_conditions, UCLouvain Dataverse (2022), ",
    "doi:10.14428/DVN/046TAO\n",
);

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
        "licensed: {}\nelectroweak threads: {}\n{}\n\
         code: 0BSD (LICENSE)\n\
         grid and QCD data (the grid {} of the release {}, data/qcd, data/cache/qcd): {}\n",
        status.licensed,
        status
            .max_threads
            .map_or("any number".to_string(), |n| n.to_string()),
        status.summary,
        pp_hj::grids::OFFICIAL.name,
        pp_hj::grids::OFFICIAL.release,
        pp_hj::masters::release::LICENCE
    ))
}

fn bank(global: &Global) -> Outcome<()> {
    let (builder, _) = global.builder()?;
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
    let skipped = calculator.bank_skipped()?;
    if !skipped.is_empty() {
        text.push_str("skipped:\n");
        for file in &skipped {
            text.push_str(&format!("  {}: {}\n", file.path.display(), file.reason));
        }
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
        Command::Licence => licence().and_then(|()| emit(CITATIONS)),
        Command::Bank => bank(&cli.global),
        Command::QcdFormFactors(args) => qcd_form_factors(&cli.global, args),
        Command::QcdCheck => qcd_check(&cli.global),
        Command::Grids { command } => grids_command(command),
    }
}

/// A QCD piece or HEFT by name.
fn qcd_contribution(name: &str) -> Outcome<Contribution> {
    let lower = name.trim().to_ascii_lowercase();
    if lower == "heft" {
        return Ok(Contribution::Heft);
    }
    Contribution::QCD
        .into_iter()
        .find(|c| {
            c.plugin_switch() == Some(lower.as_str())
                || (lower == "top" && *c == Contribution::TopLoop)
                || (lower == "bottom" && *c == Contribution::BottomLoop)
        })
        .ok_or_else(|| {
            Failure(format!(
                "unknown QCD piece '{name}': use top, bottom, ytqcd, ytmt, ytmb, ybqcd, ybmb, \
                 ybmt or heft"
            ))
        })
}

fn qcd_form_factors(global: &Global, args: &QcdFormFactorArgs) -> Outcome<()> {
    let subprocess = Subprocess::parse(&args.process)?;
    let contribution = qcd_contribution(&args.contribution)?;
    let (builder, _) = global.builder()?;
    let calculator = builder.build()?;
    let points = match args.u {
        Some(u) => calculator.invariants_with_u(vec![args.s], vec![args.t], vec![u])?,
        None => calculator.invariants(vec![args.s], vec![args.t])?,
    };
    let evaluation = if args.remainder {
        calculator.qcd_finite_remainder(contribution, subprocess, &points, args.plugin)?
    } else {
        calculator.qcd_form_factors(contribution, subprocess, &points, args.eps_order, args.plugin)?
    };
    if let Some(failure) = &evaluation.failures[0] {
        return fail(failure.clone());
    }
    let count = subprocess.channel().form_factor_count();
    let values: Vec<Value> = evaluation.values[0][..count]
        .iter()
        .zip(&evaluation.errors[0][..count])
        .map(|(value, error)| json!({"re": finite(value.re), "im": finite(value.im), "error": finite(*error)}))
        .collect();
    let parameters = calculator.parameters();
    let mut output = json!({
        "process": subprocess.label(),
        "channel": subprocess.channel().plugin_set(),
        "contribution": args.contribution.to_ascii_lowercase(),
        "eps_order": if args.remainder { json!("remainder") } else { json!(args.eps_order) },
        "normalisation": if args.plugin { "plugin" } else { "pp_hj" },
        "s": args.s,
        "t": args.t,
        // the u that was evaluated: the supplied one, else the exact completion of s and t
        "u": calculator.kinematics(&points)?.u[0],
        "MH": parameters.mh(),
        "MT": parameters.mt(),
        "MB": parameters.mb(),
        "ymt": parameters.values().ymt,
        "ymb": parameters.values().ymb,
        "mu_r": calculator.qcd_options().mu_r_or(parameters.mh()),
        "mu_m": calculator.qcd_options().mu_m_or(calculator.qcd_options().mu_r_or(parameters.mh())),
        "nf": calculator.qcd_options().nf,
        "form_factors": values,
    });
    for (name, scheme) in calculator.qcd_options().scheme_entries() {
        output[name] = json!(scheme);
    }
    emit(&format!("{}\n", serde_json::to_string_pretty(&output).map_err(|e| Failure(e.to_string()))?))
}

/// The QCD plugin's validation point (`pphj_validation_results.txt`, MadGraph order).
const QCD_VALIDATION_MOMENTA: [f64; 16] = [
    0.50000000000000000E+03, 0.0, 0.0, 0.50000000000000000E+03,
    0.50000000000000000E+03, 0.0, 0.0, -0.50000000000000000E+03,
    0.50781249999999989E+03, 0.10919109249939791E+03, 0.43788030840236956E+03, -0.19643491540070883E+03,
    0.49218750000000011E+03, -0.10919109249939793E+03, -0.43788030840236962E+03, 0.19643491540070877E+03,
];

/// The top mass (`MT = ymt`) with which the plugin's validation numbers were produced:
/// `173.0547` GeV, not the `173.05466381079324` of the `restrict_validation.dat` printed
/// next to them (at the card's value the one-loop numbers move by `-2.6e-7`..`-5.4e-7`).
const QCD_VALIDATION_MT: &str = "173.0547";

fn qcd_check(global: &Global) -> Outcome<()> {
    if global.electroweak_reference {
        return fail(
            "qcd-check starts from the QCD plugin's validation card; --electroweak-reference \
             does not apply (give single inputs such as --MT instead)",
        );
    }
    // The inputs of the plugin's restrict_validation.dat with the top mass of its printed
    // numbers; a card and input options apply on top of them, one input each.
    let base = SmInputs::from_decimals([
        "132.2319",
        "1.16639e-5",
        "91.1876",
        "125",
        QCD_VALIDATION_MT,
        QCD_VALIDATION_MT,
        "0.118",
    ])?
    .with_bottom("4.2", "4.2")?;
    let (inputs, card) = global.inputs_from(base)?;
    let (builder, _) = global.builder_with(inputs, card)?;
    let calculator = builder.build()?;
    let points = calculator.momenta(&QCD_VALIDATION_MOMENTA)?;
    let parameters = calculator.parameters();
    let mut text = format!(
        "The QCD plugin's validation point and card (pphj_validation_results.txt), at \
         MH = {}, MT = {}, ymt = {}, MB = {}, MU_R = {}, nf = {}\n(the printed numbers were \
         produced with MT = ymt = {QCD_VALIDATION_MT}, not the card's 173.05466381079324):\n\n\
         process         quantity                        pp_hj                     plugin                    relative\n",
        parameters.mh(),
        parameters.mt(),
        parameters.values().ymt,
        parameters.mb(),
        calculator.qcd_options().mu_r_or(parameters.mh()),
        calculator.qcd_options().nf,
    );
    let rows: [(&str, Subprocess, &str, f64); 8] = [
        ("P50 g g > h g", Subprocess::GgHg, "|top|^2", 1.1760899905579926E-003),
        ("P60 d d~ > h g", Subprocess::QQbarHg, "|top|^2", 7.6556204223734661E-005),
        ("P70 d g > h d", Subprocess::QgHq, "|top|^2", 2.9512722165391040E-004),
        ("P80 g d > h d", Subprocess::GqHq, "|top|^2", 4.8478304668049021E-005),
        ("P10 g g > h g", Subprocess::GgHg, "2Re((ytqcd+ytmt) top*)", -6.5051125360046573E-005),
        ("P20 d d~ > h g", Subprocess::QQbarHg, "2Re((ytqcd+ytmt) top*)", -3.8986824946822173E-005),
        ("P30 d g > h d", Subprocess::QgHq, "2Re((ytqcd+ytmt) top*)", 6.9332482079887978E-005),
        ("P40 g d > h d", Subprocess::GqHq, "2Re((ytqcd+ytmt) top*)", 1.6113997560826668E-005),
    ];
    let (mut failed, count) = (Vec::new(), rows.len());
    for (label, subprocess, term, reference) in rows {
        let quantity = NamedTerm::parse(term)?;
        let line = match calculator.evaluate_subprocess(
            subprocess,
            std::slice::from_ref(&quantity),
            &points,
            AlphaS::Reference,
            RenormalisationScale::Reference,
            HelicitySelection::Summed,
        ) {
            Ok(values) => {
                let value = values[0][0];
                format!(
                    "{label:<15} {term:<31} {value:<25.16e} {reference:<25.16e} {:+.3e}\n",
                    value / reference - 1.0
                )
            }
            Err(error) => {
                failed.push(label);
                format!("{label:<15} {term:<31} {:<25} {reference:<25.16e} ({error})\n", "-")
            }
        };
        text.push_str(&line);
    }
    emit(&text)?;
    // The table is printed in full; a row that could not be computed fails the command.
    if failed.is_empty() {
        Ok(())
    } else {
        fail(format!(
            "{} of the {} validation rows could not be computed: {}",
            failed.len(),
            count,
            failed.join(", ")
        ))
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
    let grids = matches!(cli.command, Command::Grids { .. });
    if !banner_hidden_by_user && !grids && !pp_hj::symbolic_guard::is_licensed() {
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

include!("cli/grids.rs");
