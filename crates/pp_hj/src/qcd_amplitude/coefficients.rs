//! Evaluator #2: the final amplitude files compiled into Symbolica evaluators of their
//! master coefficients, contracted with the `MS` values and assembled into Laurent
//! series in `eps` with polynomial dependence on `L = ln(mu^2/mH^2)`.
//!
//! The coefficients are evaluated at the point in units of `mH^2` (invariants and squared
//! masses divided by `mH^2`, the He masters converted, the mass dimension of each form
//! factor restored afterwards): in GeV their intermediate values leave the exponent range
//! of binary64 and double-double at high energies.
//!
//! Each amplitude set (`gghg`, `qqhg1`, `qqhg2`) and loop order has one data file
//! (`data/qcd/amplitudes/<set>-<L>l.json.gz`, written by `pp_hj_qcd_data`). A term is
//!
//! ```text
//! kernel(eps, l) * eps^p * l^q * nq^a Kmos^b Kyos^c * c(s, t, u, pp4, mt, mb, roots) * MS(label, k)
//! ```
//!
//! with `kernel = pi^j exp(eps (sum_i x_i L_i + x_l l)) Gamma(1-eps)^g`. Per data piece
//! (`top`; `ytqcd`, `ytmt`, `ytmb`, `ybmt`) the coefficients `c` are one compiled
//! evaluator. The bottom pieces (`bottom`, `ybqcd`, `ybmb`) evaluate the top expressions
//! with the loop mass `mt -> mb` (and `MS(., top, .) -> MS(., bottom, .)`); the generator
//! checked this against the top-bottom amplitude files.
//!
//! The form factors are those of the amplitude files: the plugin's `FF_i` per unit
//! Yukawa coupling, without the fudge factor (`1/(2 sqrt 2)` for `g g > H g`, `1/sqrt 2`
//! for the quark channels) and without switches.

use std::collections::HashMap;
use std::io::Read;
use std::sync::{Arc, OnceLock};
use std::time::{Duration, Instant};

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::domains::float::Complex;
use symbolica::domains::integer::Z;
use symbolica::domains::rational::Rational;
use symbolica::poly::PolyVariable;

use super::data::{AMPLITUDE_SCHEMA, AmplitudeRecord};
use super::labels::{Family, MassLabel, MasterLabel};
use super::masters::{MasterValues, parse_ms};
use super::numeric::{QcdReal, SharedProgram, magnitude, principal_sqrt};
use super::series::{Kernel, KernelLogs, LogSeries};
use crate::cache::parse_rational;
use crate::{Error, Result};

/// The amplitude sets of the old plugin used by pp_hj (`qqhg3` is `qqhg2` with the two
/// form factors exchanged, and its own files are defective at two loops).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum AmplitudeSet {
    /// `g g > H g` (channel 3), four form factors.
    Gghg,
    /// `q q~ > H g` (channel 0), two form factors.
    Qqhg1,
    /// `q g > H q` (channel 1), two form factors.
    Qqhg2,
}

impl AmplitudeSet {
    pub const ALL: [AmplitudeSet; 3] = [AmplitudeSet::Gghg, AmplitudeSet::Qqhg1, AmplitudeSet::Qqhg2];

    pub fn name(self) -> &'static str {
        match self {
            AmplitudeSet::Gghg => "gghg",
            AmplitudeSet::Qqhg1 => "qqhg1",
            AmplitudeSet::Qqhg2 => "qqhg2",
        }
    }

    /// Number of form factors.
    pub fn form_factors(self) -> usize {
        match self {
            AmplitudeSet::Gghg => 4,
            _ => 2,
        }
    }
}

/// The plugin's pieces: one-loop `yt`, `yb` and the six two-loop switches.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum QcdPiece {
    /// One loop, top Yukawa (`*1LQCD_yt`).
    Top,
    /// One loop, bottom Yukawa (`*1LQCD_yb`).
    Bottom,
    /// Two loops, top Yukawa, no closed heavy-quark loop (`ytqcd`).
    TopQcd,
    /// Two loops, top Yukawa, closed top loop (`ytmt`).
    TopTopBubble,
    /// Two loops, top Yukawa, closed bottom loop (`ytmb`).
    TopBottomBubble,
    /// Two loops, bottom Yukawa, no closed heavy-quark loop (`ybqcd`).
    BottomQcd,
    /// Two loops, bottom Yukawa, closed bottom loop (`ybmb`).
    BottomBottomBubble,
    /// Two loops, bottom Yukawa, closed top loop (`ybmt`).
    BottomTopBubble,
}

impl QcdPiece {
    pub const ALL: [QcdPiece; 8] = [
        QcdPiece::Top,
        QcdPiece::Bottom,
        QcdPiece::TopQcd,
        QcdPiece::TopTopBubble,
        QcdPiece::TopBottomBubble,
        QcdPiece::BottomQcd,
        QcdPiece::BottomBottomBubble,
        QcdPiece::BottomTopBubble,
    ];

    /// The plugin's name (`yt`, `yb` at one loop; the switch at two loops).
    pub fn plugin_name(self) -> &'static str {
        match self {
            QcdPiece::Top => "yt",
            QcdPiece::Bottom => "yb",
            QcdPiece::TopQcd => "ytqcd",
            QcdPiece::TopTopBubble => "ytmt",
            QcdPiece::TopBottomBubble => "ytmb",
            QcdPiece::BottomQcd => "ybqcd",
            QcdPiece::BottomBottomBubble => "ybmb",
            QcdPiece::BottomTopBubble => "ybmt",
        }
    }

    pub fn loops(self) -> u8 {
        match self {
            QcdPiece::Top | QcdPiece::Bottom => 1,
            _ => 2,
        }
    }

    /// The data piece and whether the loop mass is the bottom mass in place of the top.
    pub fn source(self) -> (&'static str, bool) {
        match self {
            QcdPiece::Top => ("top", false),
            QcdPiece::Bottom => ("top", true),
            QcdPiece::TopQcd => ("ytqcd", false),
            QcdPiece::TopTopBubble => ("ytmt", false),
            QcdPiece::BottomQcd => ("ytqcd", true),
            QcdPiece::BottomBottomBubble => ("ytmt", true),
            QcdPiece::TopBottomBubble => ("ytmb", false),
            QcdPiece::BottomTopBubble => ("ybmt", false),
        }
    }

    /// The masters needed: `(top one-loop, bottom one-loop, top two-loop, bottom two-loop)`.
    pub fn needs(self) -> [bool; 4] {
        match self {
            QcdPiece::Top => [true, false, false, false],
            QcdPiece::Bottom => [false, true, false, false],
            QcdPiece::TopQcd | QcdPiece::TopTopBubble => [true, false, true, false],
            QcdPiece::BottomQcd | QcdPiece::BottomBottomBubble => [false, true, false, true],
            QcdPiece::TopBottomBubble | QcdPiece::BottomTopBubble => [true, true, false, false],
        }
    }

    pub fn parse(text: &str) -> Result<QcdPiece> {
        QcdPiece::ALL
            .into_iter()
            .find(|p| p.plugin_name() == text)
            .ok_or_else(|| Error::InvalidInput(format!("unknown QCD piece {text:?}")))
    }
}

/// A phase-space point of an amplitude set: the set's invariants `(s, t_ch)` and the
/// masses, all exact (GeV^2).
#[derive(Clone, Debug, PartialEq)]
pub struct QcdPoint {
    pub s: Rational,
    pub t: Rational,
    /// `mH^2` (`pp4` of the amplitude files).
    pub mh2: Rational,
    pub mt2: Rational,
    pub mb2: Rational,
}

impl QcdPoint {
    pub fn u(&self) -> Rational {
        &(&self.mh2 - &self.s) - &self.t
    }

    /// The point of the master integrals of the loop mass squared `m2`:
    /// `(s, t, mH^2) / m2`.
    pub fn master_point(&self, m2: &Rational) -> [Rational; 3] {
        [&self.s / m2, &self.t / m2, &self.mh2 / m2]
    }
}

/// The scheme and flavour settings that enter the two-loop counterterms.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CounterTermSettings {
    /// Number of light flavours (`nq`).
    pub nf: u32,
    /// On-shell masses (`Kmos = 1`); otherwise MSbar.
    pub mass_on_shell: bool,
    /// On-shell Yukawa couplings (`Kyos = 1`); otherwise MSbar.
    pub yukawa_on_shell: bool,
}

impl Default for CounterTermSettings {
    fn default() -> Self {
        Self {
            nf: 5,
            mass_on_shell: false,
            yukawa_on_shell: false,
        }
    }
}

/// Monomials `s^a t^b u^c pp4^d mt^e mb^f` of a radicand (`e`, `f` even).
#[derive(Clone, Debug)]
struct Radicand {
    /// The radicand, for messages.
    #[allow(dead_code)]
    text: String,
    terms: Vec<(Rational, [u32; 6])>,
}

impl Radicand {
    fn evaluate(&self, x: &[Rational; 6]) -> Rational {
        let mut total = Rational::zero();
        for (c, e) in &self.terms {
            let mut v = c.clone();
            for (k, &p) in e.iter().enumerate() {
                if p > 0 {
                    // masses enter through their squares
                    let (base, power) = if k >= 4 { (&x[k], p / 2) } else { (&x[k], p) };
                    v = &v * &base.pow(u64::from(power));
                }
            }
            total = &total + &v;
        }
        total
    }
}

#[derive(Clone, Debug)]
struct Term {
    ff: usize,
    kernel: usize,
    eps_power: i32,
    log_power: u32,
    nq: u32,
    kmos: u32,
    kyos: u32,
    master: Option<(MasterLabel, usize)>,
    /// Index into the piece's compiled outputs.
    output: usize,
}

struct CompiledPiece {
    terms: Vec<Term>,
    cache: SharedProgram,
    lo: i32,
    max_log: u32,
    instructions: usize,
    origin: super::evaluator_cache::Origin,
}

/// The compiled coefficients of one amplitude set at one loop order.
pub struct CompiledAmplitude {
    pub set: AmplitudeSet,
    pub loops: u8,
    n_ff: usize,
    hi: i32,
    /// Parameter order: s, t, u, pp4, mt, mb, lnmt2, lnmb2, roots...
    roots: Vec<Radicand>,
    kernels: Vec<Kernel>,
    pieces: HashMap<String, CompiledPiece>,
    build_time: Duration,
}

/// Statistics of a compiled amplitude.
#[derive(Clone, Debug)]
pub struct CompiledStatistics {
    pub coefficients: usize,
    pub instructions: usize,
    pub roots: usize,
    pub kernels: usize,
    pub build_time: Duration,
    /// Pieces whose evaluator was loaded from the on-disk cache.
    pub loaded: usize,
}

fn data_bytes(set: AmplitudeSet, loops: u8) -> &'static [u8] {
    match (set, loops) {
        (AmplitudeSet::Gghg, 1) => include_bytes!("../../../../data/qcd/amplitudes/gghg-1l.json.gz"),
        (AmplitudeSet::Gghg, _) => include_bytes!("../../../../data/qcd/amplitudes/gghg-2l.json.gz"),
        (AmplitudeSet::Qqhg1, 1) => include_bytes!("../../../../data/qcd/amplitudes/qqhg1-1l.json.gz"),
        (AmplitudeSet::Qqhg1, _) => include_bytes!("../../../../data/qcd/amplitudes/qqhg1-2l.json.gz"),
        (AmplitudeSet::Qqhg2, 1) => include_bytes!("../../../../data/qcd/amplitudes/qqhg2-1l.json.gz"),
        (AmplitudeSet::Qqhg2, _) => include_bytes!("../../../../data/qcd/amplitudes/qqhg2-2l.json.gz"),
    }
}

/// The parsed data record of a set and loop order (no symbolic work).
pub fn record(set: AmplitudeSet, loops: u8) -> Result<AmplitudeRecord> {
    let mut text = String::new();
    flate2::read::GzDecoder::new(data_bytes(set, loops))
        .read_to_string(&mut text)
        .map_err(|e| Error::Unsupported(format!("amplitude data: {e}")))?;
    let record: AmplitudeRecord =
        serde_json::from_str(&text).map_err(|e| Error::Unsupported(format!("amplitude data: {e}")))?;
    if record.schema != AMPLITUDE_SCHEMA || record.set != set.name() || record.loops != loops {
        return Err(Error::Unsupported("amplitude data of an unexpected kind".into()));
    }
    Ok(record)
}

const NAMESPACE: &str = "pp_hj_qcd_amplitude";

/// The Horner iterations of the process-wide compiled amplitudes ([`CompiledAmplitude::shared`]).
const SHARED_HORNER: usize = 1;

/// The data pieces of every amplitude set at `loops`, each compiled into one program: the
/// one-loop amplitude, and at two loops the pieces by their closed heavy-quark loop (the
/// bottom-Yukawa pieces are these with the masses exchanged).
fn data_pieces(loops: u8) -> &'static [&'static str] {
    if loops == 1 { &["top"] } else { &["ytqcd", "ytmt", "ytmb", "ybmt"] }
}

type SharedSlot = OnceLock<std::result::Result<Arc<CompiledAmplitude>, String>>;
static SHARED: [SharedSlot; 6] = [const { OnceLock::new() }; 6];

impl CompiledAmplitude {
    /// The process-wide compiled amplitude of `set` at `loops`, built on first use.
    pub fn shared(set: AmplitudeSet, loops: u8) -> Result<Arc<CompiledAmplitude>> {
        let slot = &SHARED[(set as usize) * 2 + usize::from(loops.saturating_sub(1).min(1))];
        if let Some(built) = slot.get() {
            return built.clone().map_err(Error::Unsupported);
        }
        crate::symbolic_guard::enter("building the QCD amplitude coefficients")?;
        crate::progress::check()?;
        // Reported to a monitor before the initialiser of the slot is entered, never inside
        // it: announcing a set-up stage runs the monitor's poll (a progress display, the
        // host's interrupt check) on this thread, and a display that itself evaluates a point
        // needing these coefficients would wait inside the initialiser for the very call that
        // invoked it. Announced outside, that display's call builds them, and this one then
        // finds them built. The compilation cannot be interrupted (the compiled programs are
        // cached on disk, so later processes load them in a moment): a cancellation that
        // came with the announcement stops the call before it starts. The announcement says
        // whether the programs are compiled or read from the evaluator cache
        // ([`crate::setup`]: its wording is not part of the build recipe of this file).
        let found = Self::in_cache(set, loops);
        let mut stage = crate::progress::begin_setup(crate::setup::coefficients(set, loops, found));
        let mut here = false;
        let built = stage.check().map(|()| {
            slot.get_or_init(|| {
                here = true;
                CompiledAmplitude::new(set, loops, SHARED_HORNER).map(Arc::new).map_err(|e| e.to_string())
            })
            .clone()
        });
        // The record says what was done: a file that failed its checks was compiled again
        // (and a set that another process stored meanwhile was read).
        if let (true, Ok(Ok(amplitude))) = (here, &built) {
            let read = amplitude.statistics().loaded == amplitude.pieces.len();
            if read != found {
                stage.turned_out(crate::setup::coefficients(set, loops, read));
            }
        }
        stage.end(here && matches!(built, Ok(Ok(_))));
        built?.map_err(Error::Unsupported)
    }

    /// Whether the evaluator cache holds a compiled program for every data piece of `set`
    /// at `loops`, so that [`Self::shared`] reads them instead of compiling them (a file
    /// that turns out unusable is compiled again all the same).
    pub fn in_cache(set: AmplitudeSet, loops: u8) -> bool {
        let loops = loops.clamp(1, 2);
        data_pieces(loops).iter().all(|piece| {
            super::evaluator_cache::is_stored(data_bytes(set, loops), &format!("{}-{}l-{piece}", set.name(), loops), SHARED_HORNER)
        })
    }

    /// Parse and compile (Horner iterations `horner`; Symbolica's symbolic kernel).
    pub fn new(set: AmplitudeSet, loops: u8, horner: usize) -> Result<CompiledAmplitude> {
        crate::symbolic_guard::enter("building the QCD amplitude coefficients")?;
        let watch = Instant::now();
        let record = record(set, loops)?;
        let parse = |text: &str| {
            Atom::parse(text, NAMESPACE.to_owned(), Default::default())
                .map_err(|e| Error::Unsupported(format!("amplitude coefficient: {e}")))
        };
        let base = ["s", "t", "u", "pp4", "mt", "mb", "lnmt2", "lnmb2"];
        if record.parameters.len() < base.len() || record.parameters[..base.len()] != base {
            return Err(Error::Unsupported("amplitude data with unexpected parameters".into()));
        }
        let params: Vec<Atom> = record.parameters.iter().map(|p| parse(p)).collect::<Result<_>>()?;
        let symbols: Vec<symbolica::atom::Symbol> = base[..6]
            .iter()
            .map(|n| match parse(n)?.as_view() {
                AtomView::Var(v) => Ok(v.get_symbol()),
                _ => Err(Error::Unsupported("not a symbol".into())),
            })
            .collect::<Result<_>>()?;
        let mut roots = Vec::new();
        for (k, (name, radicand)) in record.roots.iter().enumerate() {
            if record.parameters.get(base.len() + k) != Some(name) {
                return Err(Error::Unsupported("root parameters out of order".into()));
            }
            let atom = parse(radicand)?;
            let poly: symbolica::poly::polynomial::MultivariatePolynomial<symbolica::domains::integer::IntegerRing, u16> =
                atom.try_to_polynomial(&Z, symbols.clone())
                    .map_err(|e| Error::Unsupported(format!("radicand {radicand}: {e}")))?;
            let slots: Vec<usize> = poly
                .get_vars_ref()
                .iter()
                .map(|v| match v {
                    PolyVariable::Symbol(s) => symbols
                        .iter()
                        .position(|x| x == s)
                        .ok_or_else(|| Error::Unsupported(format!("radicand {radicand} in an unknown symbol"))),
                    _ => Err(Error::Unsupported("radicand variable".into())),
                })
                .collect::<Result<_>>()?;
            let mut terms = Vec::new();
            for m in poly.into_iter() {
                let mut e = [0u32; 6];
                for (slot, &x) in slots.iter().zip(m.exponents) {
                    e[*slot] += u32::from(x);
                }
                if e[4] % 2 == 1 || e[5] % 2 == 1 {
                    return Err(Error::Unsupported(format!("radicand {radicand} with an odd mass power")));
                }
                terms.push((Rational::from(m.coefficient.clone()), e));
            }
            roots.push(Radicand {
                text: radicand.clone(),
                terms,
            });
        }
        let kernels = record
            .kernels
            .iter()
            .map(|k| {
                Ok(Kernel {
                    pi_power: k.pi_power,
                    exponents: [
                        parse_rational(&k.exponents[0])?,
                        parse_rational(&k.exponents[1])?,
                        parse_rational(&k.exponents[2])?,
                        parse_rational(&k.exponents[3])?,
                        parse_rational(&k.exponents[4])?,
                        parse_rational(&k.exponents[5])?,
                    ],
                    gamma: k.gamma,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        // group the terms per piece
        let mut grouped: HashMap<String, (Vec<Term>, Vec<usize>)> = HashMap::new();
        for t in &record.terms {
            let entry = grouped.entry(t.piece.clone()).or_default();
            let master = if t.master.is_empty() {
                None
            } else {
                Some(parse_ms(&format!("{},{}", t.master, t.order))?)
            };
            entry.0.push(Term {
                ff: usize::from(t.ff) - 1,
                kernel: t.kernel,
                eps_power: t.eps_power,
                log_power: t.log_power,
                nq: t.nq,
                kmos: t.kmos,
                kyos: t.kyos,
                master,
                output: entry.1.len(),
            });
            entry.1.push(t.coefficient);
        }
        let mut pieces = HashMap::new();
        let mut names: Vec<String> = grouped.keys().cloned().collect();
        names.sort();
        for name in names {
            let (terms, outputs) = grouped.remove(&name).expect("present");
            let (compiled, origin) = super::evaluator_cache::cached(
                data_bytes(set, loops),
                &format!("{}-{}l-{name}", set.name(), loops),
                horner,
                params.len(),
                outputs.len(),
                || {
                    let atoms = outputs
                        .iter()
                        .map(|&c| parse(&record.coefficients[c]))
                        .collect::<Result<Vec<_>>>()?;
                    Atom::evaluator_multiple(&atoms, &params)
                        .horner_iterations(horner)
                        .cores(1)
                        .build()
                        .map_err(super::evaluator_cache::compile_error)
                },
            )?;
            let lo = terms.iter().map(|t| t.eps_power).min().unwrap_or(0);
            let max_log = terms.iter().map(|t| t.log_power).max().unwrap_or(0);
            pieces.insert(
                name,
                CompiledPiece {
                    terms,
                    cache: SharedProgram::new(compiled.program),
                    lo,
                    max_log,
                    instructions: compiled.operations,
                    origin,
                },
            );
        }
        Ok(CompiledAmplitude {
            set,
            loops,
            n_ff: usize::from(record.form_factors),
            hi: if loops == 1 { 2 } else { 0 },
            roots,
            kernels,
            pieces,
            build_time: watch.elapsed(),
        })
    }

    pub fn statistics(&self) -> CompiledStatistics {
        CompiledStatistics {
            coefficients: self.pieces.values().map(|p| p.cache.outputs()).sum(),
            instructions: self.pieces.values().map(|p| p.instructions).sum(),
            roots: self.roots.len(),
            kernels: self.kernels.len(),
            build_time: self.build_time,
            loaded: self
                .pieces
                .values()
                .filter(|p| matches!(p.origin, super::evaluator_cache::Origin::Loaded(_)))
                .count(),
        }
    }

    /// The compiled programs per data piece (`top`; `ytqcd`, `ytmt`, `ytmb`, `ybmt`).
    pub fn programs(&self) -> Vec<(&str, &super::numeric::Program)> {
        let mut out: Vec<_> = self.pieces.iter().map(|(k, v)| (k.as_str(), v.cache.program())).collect();
        out.sort_by_key(|(k, _)| *k);
        out
    }

    /// Drop the idle working stacks of every program.
    pub fn release(&self) {
        for piece in self.pieces.values() {
            piece.cache.release();
        }
    }

    /// The highest stored order of `eps` (2 at one loop, 0 at two loops).
    pub fn highest_order(&self) -> i32 {
        self.hi
    }

    /// The form factors of `piece` at `point`, given the master values (all labels the
    /// piece needs, in the arithmetic `T`; He in GeV units as [`MasterValues::he`] gives
    /// them), evaluated in units of `mH^2` ([`CompiledAmplitude::evaluate_in_units`]).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for a missing master, a point on a root branch point, a
    /// non-positive `mH^2`, or a piece that does not belong to this loop order.
    pub fn evaluate<T: QcdReal>(
        &self,
        piece: QcdPiece,
        point: &QcdPoint,
        masters: &MasterValues<T>,
        settings: &CounterTermSettings,
        prototype: &T,
    ) -> Result<PieceFormFactors<T>> {
        self.evaluate_in_units(piece, point, masters, settings, prototype, &point.mh2)
    }

    /// As [`CompiledAmplitude::evaluate`], with the coefficients evaluated at the point in
    /// units of `unit2` GeV^2: the invariants and squared masses divided by `unit2`, the He
    /// masters converted ([`MasterValues::he_in_units`]), the result multiplied by
    /// `unit2^(d/2)` with `d` the mass dimension of each form factor
    /// ([`form_factor_dimension`]). The result does not depend on `unit2` in exact
    /// arithmetic; in binary64 and double-double, units near the scales of the process
    /// keep the intermediate values of the coefficients inside the exponent range (in GeV
    /// they leave it above about 0.6 TeV for the two-loop `g g > H g` coefficients).
    ///
    /// # Errors
    /// As [`CompiledAmplitude::evaluate`]; a non-positive `unit2`.
    pub fn evaluate_in_units<T: QcdReal>(
        &self,
        piece: QcdPiece,
        point: &QcdPoint,
        masters: &MasterValues<T>,
        settings: &CounterTermSettings,
        prototype: &T,
        unit2: &Rational,
    ) -> Result<PieceFormFactors<T>> {
        if unit2.is_zero() || unit2.is_negative() {
            return Err(Error::InvalidInput("the unit of the evaluation must be positive".into()));
        }
        let he = uses_he(piece).then(|| masters.he_in_units(unit2));
        self.evaluate_prepared(piece, point, masters, he.as_ref(), settings, prototype, unit2)
    }

    /// The evaluation with the He masters already in units of `unit2` (`he`; required by
    /// the pieces with a closed loop of the other quark).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn evaluate_prepared<T: QcdReal>(
        &self,
        piece: QcdPiece,
        point: &QcdPoint,
        masters: &MasterValues<T>,
        he: Option<&MasterValues<T>>,
        settings: &CounterTermSettings,
        prototype: &T,
        unit2: &Rational,
    ) -> Result<PieceFormFactors<T>> {
        if piece.loops() != self.loops {
            return Err(Error::InvalidInput(format!(
                "piece {} is not a {}-loop piece",
                piece.plugin_name(),
                self.loops
            )));
        }
        if point.mh2.is_zero() || point.mh2.is_negative() {
            return Err(Error::InvalidInput("the Higgs mass must be positive".into()));
        }
        if unit2.is_zero() || unit2.is_negative() {
            return Err(Error::InvalidInput("the unit of the evaluation must be positive".into()));
        }
        let (name, swap) = piece.source();
        let needs = piece.needs();
        if (needs[1] || needs[3]) && point.mb2.is_zero() || (needs[0] || needs[2]) && point.mt2.is_zero() {
            return Err(Error::InvalidInput(format!(
                "the piece {} needs a non-zero mass of every quark it involves",
                piece.plugin_name()
            )));
        }
        let compiled = self
            .pieces
            .get(name)
            .ok_or_else(|| Error::Unsupported(format!("no data for the piece {name}")))?;
        let p = prototype;
        // the point in units of unit2
        let unit = |x: &Rational| x / unit2;
        let (mt2, mb2) = if swap {
            (unit(&point.mb2), unit(&point.mt2))
        } else {
            (unit(&point.mt2), unit(&point.mb2))
        };
        let (s, t, mh2) = (unit(&point.s), unit(&point.t), unit(&point.mh2));
        let u = &(&mh2 - &s) - &t;
        let exact = [s.clone(), t.clone(), u.clone(), mh2.clone(), mt2.clone(), mb2.clone()];
        let c = |x: T| Complex::new(x, p.zero());
        let mt2f = p.from_rational(&mt2);
        let mb2f = p.from_rational(&mb2);
        let ln = |x: &T| if x.is_zero() { p.zero() } else { x.log() };
        let mut params = vec![
            c(p.from_rational(&s)),
            c(p.from_rational(&t)),
            c(p.from_rational(&u)),
            c(p.from_rational(&mh2)),
            c(mt2f.clone().sqrt()),
            c(mb2f.clone().sqrt()),
            c(ln(&mt2f)),
            c(ln(&mb2f)),
        ];
        for r in &self.roots {
            params.push(principal_sqrt(p, &r.evaluate(&exact)));
        }
        let values = compiled.cache.evaluate(p, &params);
        // contract with the masters: (ff, kernel, eps power, log power) -> (sum, |sum|, err)
        let nq = p.from_i64(i64::from(settings.nf));
        let kmos = if settings.mass_on_shell { p.one() } else { p.zero() };
        let kyos = if settings.yukawa_on_shell { p.one() } else { p.zero() };
        let pow = |x: &T, n: u32| {
            let mut v = p.one();
            for _ in 0..n {
                v = v * x;
            }
            v
        };
        type Slot = (usize, usize, i32, u32);
        let mut sums: HashMap<Slot, (Complex<T>, f64, f64)> = HashMap::new();
        for t in &compiled.terms {
            let factor = pow(&nq, t.nq) * &pow(&kmos, t.kmos) * &pow(&kyos, t.kyos);
            if factor.is_zero() {
                continue;
            }
            let mut v = values[t.output].clone() * Complex::new(factor.clone(), p.zero());
            let mut err = 0.0;
            if let Some((label, order)) = &t.master {
                let label = if swap { swap_mass(label) } else { *label };
                let source = if label.family == Family::He {
                    he.ok_or_else(|| Error::InvalidInput(format!("missing He master {label}")))?
                } else {
                    masters
                };
                let m = source.get(&label, *order).ok_or_else(|| {
                    Error::InvalidInput(format!("missing master {label} order {order}"))
                })?;
                err = magnitude(&values[t.output]) * factor.to_f64().abs() * source.error(&label, *order);
                v = v * m.clone();
            }
            let size = magnitude(&v);
            let e = sums
                .entry((t.ff, t.kernel, t.eps_power, t.log_power))
                .or_insert((Complex::new(p.zero(), p.zero()), 0.0, 0.0));
            e.0 = e.0.clone() + v;
            e.1 += size;
            e.2 += err;
        }
        // kernel series and convolution, in l = ln(mu^2 / unit2)
        let logs = KernelLogs::new(p, &p.from_rational(&unit(&point.mt2)), &p.from_rational(&unit(&point.mb2)));
        let order = (self.hi - compiled.lo).max(0) as usize;
        let mut kernel_series: HashMap<usize, Vec<Vec<Complex<T>>>> = HashMap::new();
        let degree = compiled.max_log as usize + order;
        let mut out: Vec<LogSeries<T>> = (0..self.n_ff).map(|_| LogSeries::zero(p, compiled.lo, self.hi, degree)).collect();
        let mut sizes = vec![vec![vec![0.0f64; degree + 1]; (self.hi - compiled.lo + 1) as usize]; self.n_ff];
        let mut errors = sizes.clone();
        for ((ff, kernel, eps_power, log_power), (sum, size, err)) in sums {
            let k = kernel_series
                .entry(kernel)
                .or_insert_with(|| self.kernels[kernel].series(&logs, order, swap));
            for (i, row) in k.iter().enumerate() {
                let e = eps_power + i as i32;
                if e > self.hi {
                    break;
                }
                let slot = (e - compiled.lo) as usize;
                for (n, kv) in row.iter().enumerate() {
                    if kv.re.is_zero() && kv.im.is_zero() {
                        continue;
                    }
                    let q = n + log_power as usize;
                    out[ff].c[slot][q] = out[ff].c[slot][q].clone() + kv.clone() * sum.clone();
                    let km = magnitude(kv);
                    sizes[ff][slot][q] += km * size;
                    errors[ff][slot][q] += km * err;
                }
            }
        }
        // to L = ln(mu^2 / mH^2): l = L + ln(mH^2 / unit2)
        if mh2 != Rational::one() {
            let shift = p.from_rational(&mh2).log();
            let bound = shift.to_f64();
            for i in 0..self.n_ff {
                out[i] = out[i].shift_log(&shift);
                sizes[i] = shift_bounds(&sizes[i], bound);
                errors[i] = shift_bounds(&errors[i], bound);
            }
        }
        // the mass dimension: times unit2^(d/2)
        for (i, series) in out.iter_mut().enumerate() {
            let d = form_factor_dimension(self.set, i);
            let factor = unit_power(p, unit2, d);
            let f = factor.to_f64();
            for row in series.c.iter_mut() {
                for z in row.iter_mut() {
                    *z = z.clone() * Complex::new(factor.clone(), p.zero());
                }
            }
            for row in sizes[i].iter_mut().chain(errors[i].iter_mut()) {
                for x in row.iter_mut() {
                    *x *= f;
                }
            }
        }
        Ok(PieceFormFactors {
            piece,
            values: out,
            sizes,
            master_errors: errors,
        })
    }
}

/// Whether the piece contains He masters (a closed loop of the other quark).
pub(crate) fn uses_he(piece: QcdPiece) -> bool {
    matches!(piece, QcdPiece::TopBottomBubble | QcdPiece::BottomTopBubble)
}

/// The mass dimension of form factor `ff` (from 0) of `set`: the form factors of every
/// piece and loop order scale as `lambda^d` when all masses and `mu` scale by `lambda` and
/// the invariants by `lambda^2`. It is `-3` for every form factor of the three sets
/// (tested in `qcd_form_factors::evaluation_units_do_not_matter`).
pub fn form_factor_dimension(_set: AmplitudeSet, _ff: usize) -> i32 {
    -3
}

/// `unit2^(d/2)` in the arithmetic of `p`.
fn unit_power<T: QcdReal>(p: &T, unit2: &Rational, d: i32) -> T {
    let half = unit2.pow(u64::from(d.unsigned_abs() / 2));
    let mut v = p.from_rational(&half);
    if d % 2 != 0 {
        v = v * &p.from_rational(unit2).sqrt();
    }
    if d < 0 { p.one() / &v } else { v }
}

/// Bounds `b[order][n]` of a polynomial in `l` moved to `x = l - shift` (binomial weights,
/// `|shift|`).
fn shift_bounds(b: &[Vec<f64>], shift: f64) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0; b.first().map_or(0, Vec::len)]; b.len()];
    for (row_in, row_out) in b.iter().zip(out.iter_mut()) {
        for (n, &x) in row_in.iter().enumerate() {
            // (x + a)^n = sum_m binom(n, m) a^(n-m) x^m
            let mut binom = 1.0;
            for m in 0..=n {
                if m > 0 {
                    binom = binom * (n - m + 1) as f64 / m as f64;
                }
                row_out[m] += x * binom * shift.abs().powi((n - m) as i32);
            }
        }
    }
    out
}

/// The label with `top` and `bottom` exchanged (for the bottom pieces).
fn swap_mass(label: &MasterLabel) -> MasterLabel {
    let mass = match label.mass {
        MassLabel::Top => MassLabel::Bottom,
        MassLabel::Bottom => MassLabel::Top,
        MassLabel::TopBottom => MassLabel::BottomTop,
        MassLabel::BottomTop => MassLabel::TopBottom,
    };
    MasterLabel { mass, ..*label }
}

/// The form factors of one piece at one point: per form factor a series in `eps` with
/// polynomial coefficients in `L = ln(mu^2 / mH^2)` (GeV units, as the amplitude files),
/// the sums of the magnitudes of the contributions (cancellation) and the propagated
/// master errors, of the same shape.
#[derive(Clone, Debug)]
pub struct PieceFormFactors<T: QcdReal> {
    pub piece: QcdPiece,
    pub values: Vec<LogSeries<T>>,
    /// `sizes[ff][order - lo][n]`: sum of `|contribution|`.
    pub sizes: Vec<Vec<Vec<f64>>>,
    /// Propagated absolute master errors, same shape.
    pub master_errors: Vec<Vec<Vec<f64>>>,
}
