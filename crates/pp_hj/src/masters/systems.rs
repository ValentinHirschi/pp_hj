//! The differential-equation systems of the one-loop (14 masters) and two-loop (447
//! masters) bases of the pure-QCD amplitudes, as exact data and as RustFlow systems.
//!
//! # What a system is
//!
//! For the vector `I` of masters of one basis, at fixed loop mass `m`,
//!
//! ```text
//! dI/dv = A_v(pp4, s, t, eps) I,      A_v = sum_{k=0}^{5} eps^k A_v^(k),      v in {pp4, s, t},
//! ```
//!
//! with `pp4 = mH^2/m^2`, `s` and `t` in units of `m^2` (the mass set to one). The entries
//! of `A_v^(k)` are exact rational functions of `pp4, s, t` and of the registered square
//! roots `r_n = sqrt(R_n(pp4, s, t))`. The masters are normalised to start at `eps^0`, and
//! the six orders `eps^0..eps^5` of the masters are the orders the amplitudes need; the
//! hierarchy `Y_k' = sum_{j<=k} A^(j) Y_(k-j)` uses only `A^(0..k)`, so the truncation of the
//! matrices after `eps^5` is exact for these orders.
//!
//! * The one-loop system ([`System::OneLoop`]) is in `eps` form: only `A^(1)` is non-zero.
//! * The two-loop system ([`System::TwoLoop`]) is not: `A^(0)` and `A^(2..5)` are non-zero
//!   in the elliptic and other non-canonical sectors.
//!
//! The matrices are those of the DiffExp sessions of the `linlo_pp_hj` plugin
//! (arXiv:2206.10490), exported once to text and shipped in `data/qcd/systems` (see the
//! README there for the provenance). They are read with Symbolica; nothing here needs
//! Mathematica.
//!
//! # Roots and their sheet
//!
//! DiffExp continues every root with `+i0` on its radicand. At a real point that is the
//! principal branch: `r_n = sqrt(R_n) > 0` for `R_n > 0`, `r_n = +i sqrt(-R_n)` for
//! `R_n < 0`. The boundary values of the grid belong to this sheet ([`root_values`],
//! [`physical_sheets`]); a point with `R_n = 0` is a branch point and has no sheet.
//!
//! # Weight
//!
//! The coordinates are in units of the loop mass, so the system is not scale free:
//! `sum_v v A_v != 0`. With masters of weight `(m^2)^(-L eps)` (`L` loops), the derivative
//! with respect to the mass squared, at `m^2 = 1`, is
//! `A_(m^2) = -L eps 1 - sum_v v A_v` ([`mass_derivative`]). The integrability of the
//! system together with this derivative is automatic, so the weight relation is not a
//! check of the matrices by itself; the one-loop weight is confirmed by the factorisation
//! of the two-mass family (`He = sigma 1L(mb) 1L(mt) (mb^2 mt^2)^(-eps)`), and the
//! two-mass system satisfies the Euler identity `sum_v v A_v = -2 eps 1` exactly
//! ([`check_euler_identity`]).

use std::collections::{BTreeMap, HashMap};
use std::io::Read;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::Coefficient;
use symbolica::domains::float::{Complex, Float, Real, RealLike};
use symbolica::domains::rational::Rational;
use symbolica_amflow::algebraic::{AlgebraicKinematicSystem, SquareRoot};
use symbolica_amflow::{ComplexFloat, Precision};

use crate::{Error, Result};

/// Schema name of a shipped system document.
pub const SCHEMA: &str = "pp_hj-qcd-de-system-v1";

/// Conventions every system document follows; part of the fingerprint.
pub const CONVENTIONS: &str = "dI/dv = sum_k eps^k A_v^(k) I for k = 0..orders-1 (the DE truncated after \
the last order, exact for the master orders eps^0..eps^(orders-1)); masters normalised to start at \
eps^0, in the order of the basis list; coordinates pp4 = mH^2/m^2, s and t in units of the loop mass \
squared m^2; r_n = sqrt(R_n) continued with +i0 on the radicand (the principal branch at real \
points); A_v^(k)[row][column] multiplies master column in the derivative of master row";

/// Number of epsilon orders of the masters and of the truncated matrices: `eps^0..eps^5`.
pub const ORDERS: usize = 6;

/// One of the two systems of the pure-QCD amplitudes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, Serialize, Deserialize)]
pub enum System {
    /// The one-loop basis `1LCombined`: 14 masters, 11 square roots, `eps` form.
    OneLoop,
    /// The two-loop basis `2LCombined`: 447 masters, 35 square roots, not `eps` form.
    TwoLoop,
}

impl System {
    /// Both systems.
    pub const ALL: [System; 2] = [System::OneLoop, System::TwoLoop];

    /// Short name: `qcd-1l` or `qcd-2l`.
    pub fn name(self) -> &'static str {
        match self {
            System::OneLoop => "qcd-1l",
            System::TwoLoop => "qcd-2l",
        }
    }

    /// The name of the basis in the plugin and in its grid: `1LCombined` or `2LCombined`.
    pub fn grid_name(self) -> &'static str {
        match self {
            System::OneLoop => "1LCombined",
            System::TwoLoop => "2LCombined",
        }
    }

    /// Parse `qcd-1l`, `1l`, `1LCombined`, `qcd-2l`, `2l` or `2LCombined` (any case).
    pub fn parse(name: &str) -> Result<System> {
        match name.to_ascii_lowercase().as_str() {
            "qcd-1l" | "1l" | "1lcombined" | "one-loop" => Ok(System::OneLoop),
            "qcd-2l" | "2l" | "2lcombined" | "two-loop" => Ok(System::TwoLoop),
            _ => Err(Error::InvalidInput(format!(
                "unknown QCD system '{name}' (expected qcd-1l or qcd-2l)"
            ))),
        }
    }

    /// Number of loops `L`; the masters have weight `(m^2)^(-L eps)`.
    pub fn loops(self) -> u32 {
        match self {
            System::OneLoop => 1,
            System::TwoLoop => 2,
        }
    }

    /// Number of masters.
    pub fn dimension(self) -> usize {
        match self {
            System::OneLoop => 14,
            System::TwoLoop => 447,
        }
    }

    /// Number of registered square roots.
    pub fn root_count(self) -> usize {
        match self {
            System::OneLoop => 11,
            System::TwoLoop => 35,
        }
    }

    /// The gzip-compressed system document shipped in `data/qcd/systems`.
    pub fn compressed_document(self) -> &'static [u8] {
        match self {
            System::OneLoop => include_bytes!("../../../../data/qcd/systems/1l.json.gz"),
            System::TwoLoop => include_bytes!("../../../../data/qcd/systems/2l.json.gz"),
        }
    }

    /// The shipped system document, parsed once per process.
    pub fn document(self) -> Result<&'static SystemDocument> {
        static ONE: OnceLock<std::result::Result<SystemDocument, String>> = OnceLock::new();
        static TWO: OnceLock<std::result::Result<SystemDocument, String>> = OnceLock::new();
        let cell = match self {
            System::OneLoop => &ONE,
            System::TwoLoop => &TWO,
        };
        cell.get_or_init(|| {
            let document = SystemDocument::from_gzip(self.compressed_document())
                .map_err(|error| error.to_string())?;
            if document.system != self.name() {
                return Err(format!(
                    "the shipped document of {} declares {}",
                    self.name(),
                    document.system
                ));
            }
            Ok(document)
        })
        .as_ref()
        .map_err(|message| Error::InvalidInput(message.clone()))
    }

    /// The mathematical fingerprint of the shipped system ([`SystemDocument::fingerprint`]).
    pub fn fingerprint(self) -> Result<&'static str> {
        static ONE: OnceLock<String> = OnceLock::new();
        static TWO: OnceLock<String> = OnceLock::new();
        let cell = match self {
            System::OneLoop => &ONE,
            System::TwoLoop => &TWO,
        };
        if let Some(value) = cell.get() {
            return Ok(value);
        }
        let fingerprint = self.document()?.fingerprint();
        Ok(cell.get_or_init(|| fingerprint))
    }
}

impl std::fmt::Display for System {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// A master of a basis: `(family, index, permutation)`, the plugin's
/// `SWAPMAS[family, index, permutation]`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MasterLabel(pub String, pub u32, pub u32);

/// A registered square root: `(symbol, radicand)`, `symbol = sqrt(radicand)`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct RootEntry(pub String, pub String);

/// A `+i0` prescription of the plugin's solver: `(polynomial, sign)`, the polynomial
/// receives `sign * i0`. These polynomials are the singular loci the solver knows of.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PrescriptionEntry(pub String, pub i8);

/// A non-zero matrix entry: `(row, column, expression)`, zero-based.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct MatrixEntry(pub u32, pub u32, pub String);

/// Where a document comes from.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Provenance {
    /// Source of the matrices.
    pub source: String,
    /// The export file this document was packed from, relative to the export root.
    pub export: String,
    /// SHA-256 of that export file.
    pub export_sha256: String,
    /// Tool versions of the export.
    pub export_tools: String,
    /// The plugin solver's session settings, as text.
    pub session: String,
}

/// The exact content of a system: what `data/qcd/systems/*.json.gz` holds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SystemDocument {
    /// [`SCHEMA`].
    pub schema: String,
    /// [`System::name`].
    pub system: String,
    /// What the document holds.
    pub description: String,
    /// The coordinates, in the order of the plugin: `pp4, s, t`.
    pub variables: Vec<String>,
    /// Units of the coordinates.
    pub units: String,
    /// Number of epsilon orders of the matrices ([`ORDERS`]).
    pub orders: usize,
    /// The basis, in order.
    pub masters: Vec<MasterLabel>,
    /// The registered square roots `r1, r2, ...` in order.
    pub roots: Vec<RootEntry>,
    /// The plugin solver's `+i0` prescriptions.
    pub prescriptions: Vec<PrescriptionEntry>,
    /// Where the matrices come from.
    pub provenance: Provenance,
    /// `matrices[variable][k]`: the non-zero entries of `A_variable^(k)`.
    pub matrices: BTreeMap<String, Vec<Vec<MatrixEntry>>>,
}

impl SystemDocument {
    /// Read a gzip-compressed JSON document.
    pub fn from_gzip(bytes: &[u8]) -> Result<SystemDocument> {
        let mut text = String::new();
        flate2::read::GzDecoder::new(bytes)
            .read_to_string(&mut text)
            .map_err(|error| Error::InvalidInput(format!("system document: {error}")))?;
        let document: SystemDocument = serde_json::from_str(&text)
            .map_err(|error| Error::InvalidInput(format!("system document: {error}")))?;
        document.validate()?;
        Ok(document)
    }

    /// The document as compact JSON, gzip-compressed at the highest level (deterministic).
    pub fn to_gzip(&self) -> Result<Vec<u8>> {
        let text = serde_json::to_vec(self)
            .map_err(|error| Error::InvalidInput(format!("system document: {error}")))?;
        let mut encoder =
            flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::best());
        std::io::Write::write_all(&mut encoder, &text)?;
        Ok(encoder.finish()?)
    }

    /// Check the shape: schema, coordinates, orders, indices in range, unique entries.
    pub fn validate(&self) -> Result<()> {
        let bad = |what: String| Err(Error::InvalidInput(format!("system document: {what}")));
        if self.schema != SCHEMA {
            return bad(format!("schema '{}' is not {SCHEMA}", self.schema));
        }
        if self.variables != ["pp4", "s", "t"] {
            return bad(format!("coordinates {:?} are not pp4, s, t", self.variables));
        }
        if self.orders != ORDERS {
            return bad(format!("{} epsilon orders instead of {ORDERS}", self.orders));
        }
        for (k, root) in self.roots.iter().enumerate() {
            if root.0 != format!("r{}", k + 1) {
                return bad(format!("root {} is named {}", k + 1, root.0));
            }
        }
        if self.matrices.keys().ne(self.variables.iter()) {
            return bad("matrices are not given for exactly the coordinates".into());
        }
        let n = self.masters.len() as u32;
        for (variable, orders) in &self.matrices {
            if orders.len() != self.orders {
                return bad(format!("{variable}: {} orders", orders.len()));
            }
            for (k, entries) in orders.iter().enumerate() {
                let mut seen = std::collections::BTreeSet::new();
                for entry in entries {
                    if entry.0 >= n || entry.1 >= n || entry.2.trim().is_empty() {
                        return bad(format!("{variable}^{k}: entry {entry:?} out of range"));
                    }
                    if !seen.insert((entry.0, entry.1)) {
                        return bad(format!("{variable}^{k}: entry ({}, {}) twice", entry.0, entry.1));
                    }
                }
            }
        }
        Ok(())
    }

    /// Number of non-zero entries of `A_variable^(k)`.
    pub fn nonzero(&self, variable: &str, k: usize) -> usize {
        self.matrices
            .get(variable)
            .and_then(|orders| orders.get(k))
            .map_or(0, Vec::len)
    }

    /// The mathematical fingerprint: the SHA-256 (64 hexadecimal digits) of the schema, the
    /// conventions, the coordinates, the basis, the roots, the prescriptions and every
    /// matrix entry in a canonical order. Independent of the build, of the provenance text
    /// and of the JSON layout; a change of the mathematics changes it.
    pub fn fingerprint(&self) -> String {
        let mut hash = Sha256::new();
        let mut put = |text: &str| {
            hash.update((text.len() as u64).to_le_bytes());
            hash.update(text.as_bytes());
        };
        put(SCHEMA);
        put(CONVENTIONS);
        put(&self.system);
        put(&self.variables.join(","));
        put(&self.orders.to_string());
        for master in &self.masters {
            put(&format!("{}:{}:{}", master.0, master.1, master.2));
        }
        for root in &self.roots {
            put(&format!("{}={}", root.0, root.1));
        }
        for prescription in &self.prescriptions {
            put(&format!("{}:{}", prescription.0, prescription.1));
        }
        for (variable, orders) in &self.matrices {
            for (k, entries) in orders.iter().enumerate() {
                let mut sorted: Vec<&MatrixEntry> = entries.iter().collect();
                sorted.sort_by_key(|entry| (entry.0, entry.1));
                for entry in sorted {
                    put(&format!("{variable}^{k}[{},{}]={}", entry.0, entry.1, entry.2));
                }
            }
        }
        hash.finalize()
            .iter()
            .map(|byte| format!("{byte:02x}"))
            .collect()
    }

    /// Parse every expression with Symbolica, with all symbols in `namespace`.
    pub fn parse(&self, namespace: &str) -> Result<ParsedSystem> {
        crate::symbolic_guard::enter("parsing a QCD differential-equation system")?;
        let system = System::parse(&self.system)?;
        let parse = |text: &str| -> Result<Atom> {
            Atom::parse(text, namespace.to_owned(), Default::default()).map_err(|error| {
                Error::InvalidInput(format!("{}: cannot parse '{text}': {error}", self.system))
            })
        };
        let symbol = |name: &str| -> Result<Symbol> {
            match parse(name)?.as_view() {
                AtomView::Var(v) => Ok(v.get_symbol()),
                _ => Err(Error::InvalidInput(format!("{name} is not a symbol"))),
            }
        };
        let variables = self
            .variables
            .iter()
            .map(|name| symbol(name))
            .collect::<Result<Vec<_>>>()?;
        let roots = self
            .roots
            .iter()
            .map(|root| {
                Ok(SquareRoot {
                    symbol: symbol(&root.0)?,
                    radicand: parse(&root.1)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let prescriptions = self
            .prescriptions
            .iter()
            .map(|p| Ok((parse(&p.0)?, p.1)))
            .collect::<Result<Vec<_>>>()?;
        let entries = self
            .variables
            .iter()
            .map(|variable| {
                self.matrices[variable]
                    .iter()
                    .map(|entries| {
                        entries
                            .iter()
                            .map(|e| Ok((e.0 as usize, e.1 as usize, parse(&e.2)?)))
                            .collect::<Result<Vec<_>>>()
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(ParsedSystem {
            system,
            dimension: self.masters.len(),
            orders: self.orders,
            variables,
            epsilon: symbol("eps")?,
            roots,
            prescriptions,
            entries,
        })
    }

    /// Pack a system exported from the plugin's sessions (`linlo DE system export v1`, the
    /// one-off export described in `data/qcd/systems/README.md`) into a shipped document.
    /// `export_name` and `export_sha256` identify the export file.
    pub fn from_export(
        export: &serde_json::Value,
        export_name: &str,
        export_sha256: &str,
    ) -> Result<SystemDocument> {
        let bad = |what: &str| Error::InvalidInput(format!("system export: {what}"));
        let text = |value: &serde_json::Value, what: &str| -> Result<String> {
            value.as_str().map(str::to_owned).ok_or_else(|| bad(what))
        };
        if export["format"] != "linlo DE system export v1" {
            return Err(bad("not a 'linlo DE system export v1' file"));
        }
        let system = match export["system"].as_str() {
            Some("1L") => System::OneLoop,
            Some("2L") => System::TwoLoop,
            _ => return Err(bad("system is not 1L or 2L")),
        };
        let variables = export["variables"]
            .as_array()
            .ok_or_else(|| bad("variables"))?
            .iter()
            .map(|v| text(v, "variable"))
            .collect::<Result<Vec<_>>>()?;
        let masters = export["masters"]
            .as_array()
            .ok_or_else(|| bad("masters"))?
            .iter()
            .map(|label| {
                let label = text(label, "master")?;
                let inner = label
                    .strip_prefix("SWAPMAS[")
                    .and_then(|rest| rest.strip_suffix(']'))
                    .ok_or_else(|| bad(&format!("master label {label}")))?;
                let parts: Vec<&str> = inner.split(',').map(str::trim).collect();
                if parts.len() != 3 {
                    return Err(bad(&format!("master label {label}")));
                }
                Ok(MasterLabel(
                    parts[0].trim_matches('"').to_owned(),
                    parts[1].parse().map_err(|_| bad(&label))?,
                    parts[2].parse().map_err(|_| bad(&label))?,
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let roots = export["radicands"]
            .as_array()
            .ok_or_else(|| bad("radicands"))?
            .iter()
            .map(|r| Ok(RootEntry(text(&r["symbol"], "root")?, text(&r["radicand"], "radicand")?)))
            .collect::<Result<Vec<_>>>()?;
        let prescriptions = export["delta_prescriptions_wolfram"]
            .as_array()
            .ok_or_else(|| bad("prescriptions"))?
            .iter()
            .map(|p| {
                let sign = p[1].as_i64().ok_or_else(|| bad("prescription sign"))?;
                Ok(PrescriptionEntry(
                    text(&p[0], "prescription")?,
                    i8::try_from(sign).map_err(|_| bad("prescription sign"))?,
                ))
            })
            .collect::<Result<Vec<_>>>()?;
        let orders = export["eps_orders"]
            .as_array()
            .ok_or_else(|| bad("eps_orders"))?
            .len();
        let mut matrices: BTreeMap<String, Vec<Vec<MatrixEntry>>> = variables
            .iter()
            .map(|v| (v.clone(), vec![Vec::new(); orders]))
            .collect();
        for matrix in export["matrices"].as_array().ok_or_else(|| bad("matrices"))? {
            let variable = text(&matrix["variable"], "matrix variable")?;
            let k = matrix["eps_order"].as_u64().ok_or_else(|| bad("eps_order"))? as usize;
            let slot = matrices
                .get_mut(&variable)
                .and_then(|o| o.get_mut(k))
                .ok_or_else(|| bad("matrix outside the declared variables or orders"))?;
            if matrix["dimension"].as_u64() != Some(masters.len() as u64) {
                return Err(bad("matrix dimension"));
            }
            for entry in matrix["entries"].as_array().ok_or_else(|| bad("entries"))? {
                let row = entry[0].as_u64().ok_or_else(|| bad("row"))?;
                let column = entry[1].as_u64().ok_or_else(|| bad("column"))?;
                if row == 0 || column == 0 {
                    return Err(bad("indices are one-based"));
                }
                slot.push(MatrixEntry(
                    (row - 1) as u32,
                    (column - 1) as u32,
                    text(&entry[2], "entry")?,
                ));
            }
            if slot.len() as u64 != matrix["nonzero"].as_u64().unwrap_or(u64::MAX) {
                return Err(bad("non-zero count disagrees with the entries"));
            }
        }
        let configuration = &export["session_configuration"];
        let session = ["ExpansionOrder", "AccuracyGoal", "ChopPrecision", "WorkingPrecision"]
            .iter()
            .filter_map(|key| configuration[key].as_str().map(|v| format!("{key} = {v}")))
            .collect::<Vec<_>>()
            .join(", ");
        let document = SystemDocument {
            schema: SCHEMA.to_owned(),
            system: system.name().to_owned(),
            description: format!(
                "Differential equations of the {} basis ({} masters) of the pure-QCD p p > H j \
                 amplitudes with a massive quark loop: dI/dv = sum_k eps^k A_v^(k) I, k = 0..{}, \
                 v in (pp4, s, t), exact; see the conventions in pp_hj::masters::systems.",
                system.grid_name(),
                masters.len(),
                orders - 1
            ),
            variables,
            units: "pp4 = mH^2/m^2, s and t divided by the loop mass squared m^2".to_owned(),
            orders,
            masters,
            roots,
            prescriptions,
            provenance: Provenance {
                source: "DiffExp sessions Dependencies/Server/Sessions of the linlo_pp_hj \
                         plugin (arXiv:2206.10490), DiffExp`Private`ExpansionMatrices"
                    .to_owned(),
                export: export_name.to_owned(),
                export_sha256: export_sha256.to_owned(),
                export_tools: "one-off Wolfram Language export (oracle use), Wolfram 15.0.1, \
                               DiffExp 1.0.8; re-import identical (SameQ), Symbolica parse \
                               counts equal"
                    .to_owned(),
                session,
            },
            matrices,
        };
        document.validate()?;
        if document.masters.len() != system.dimension()
            || document.roots.len() != system.root_count()
        {
            return Err(bad("dimension or root count of the system"));
        }
        Ok(document)
    }
}

/// A system parsed into Symbolica expressions.
#[derive(Clone, Debug)]
pub struct ParsedSystem {
    /// Which system.
    pub system: System,
    /// Number of masters.
    pub dimension: usize,
    /// Number of epsilon orders of the matrices.
    pub orders: usize,
    /// The coordinate symbols `pp4, s, t`.
    pub variables: Vec<Symbol>,
    /// The symbol of the dimensional regulator.
    pub epsilon: Symbol,
    /// The registered roots, in order.
    pub roots: Vec<SquareRoot>,
    /// The `+i0` prescriptions of the plugin's solver.
    pub prescriptions: Vec<(Atom, i8)>,
    /// `entries[variable][k]`: the non-zero entries `(row, column, value)` of `A^(k)`.
    pub entries: Vec<Vec<Vec<(usize, usize, Atom)>>>,
}

impl ParsedSystem {
    /// The shipped system, parsed in `namespace`.
    pub fn load(system: System, namespace: &str) -> Result<ParsedSystem> {
        system.document()?.parse(namespace)
    }

    /// The RustFlow system `dI/dv = (sum_k eps^k A_v^(k)) I` with the registered roots.
    pub fn kinematic_system(&self) -> AlgebraicKinematicSystem {
        // Only called on a parsed system, whose parsing passed the guard on this process.
        let epsilon = Atom::var(self.epsilon);
        let derivatives = self
            .variables
            .iter()
            .zip(&self.entries)
            .map(|(&variable, orders)| {
                let mut matrix = vec![vec![Atom::new(); self.dimension]; self.dimension];
                for (k, entries) in orders.iter().enumerate() {
                    let power = epsilon.pow(Atom::num(k as i64));
                    for (row, column, value) in entries {
                        let term = if k == 0 {
                            value.clone()
                        } else {
                            value * &power
                        };
                        matrix[*row][*column] = &matrix[*row][*column] + &term;
                    }
                }
                (variable, matrix)
            })
            .collect();
        AlgebraicKinematicSystem {
            epsilon: self.epsilon,
            derivatives,
            roots: self.roots.clone(),
        }
    }

    /// The root values on the physical (`+i0`, here principal) sheet at the real point
    /// `point = (pp4, s, t)`; an error at a branch point.
    pub fn root_values(&self, point: &[Rational; 3], precision: Precision) -> Result<Vec<ComplexFloat>> {
        root_values(&self.roots, &self.variables, point, precision)
    }

    /// The numerical matrices `A_v^(k)` at `point`, `values[v][k] = [(row, column, value)]`,
    /// with the given root values (in order of the registered roots).
    pub fn evaluate(
        &self,
        point: &[ComplexFloat; 3],
        roots: &[ComplexFloat],
        precision: Precision,
    ) -> Result<NumericMatrices> {
        crate::symbolic_guard::enter("evaluating a QCD differential-equation system")?;
        let mut map: HashMap<Atom, ComplexFloat> = HashMap::new();
        for (symbol, value) in self.variables.iter().zip(point) {
            map.insert(Atom::var(*symbol), value.clone());
        }
        for (root, value) in self.roots.iter().zip(roots) {
            map.insert(Atom::var(root.symbol), value.clone());
        }
        let values = self
            .entries
            .iter()
            .map(|orders| {
                orders
                    .iter()
                    .map(|entries| {
                        entries
                            .iter()
                            .map(|(row, column, value)| {
                                let v: ComplexFloat = value
                                    .evaluate_with_prec(&map, precision.bits)
                                    .map_err(|error| {
                                        Error::InvalidInput(format!(
                                            "cannot evaluate an entry of {}: {error}",
                                            self.system
                                        ))
                                    })?;
                                if !v.re.is_finite() || !v.im.is_finite() {
                                    return Err(Error::Kinematics(format!(
                                        "{}: entry ({row}, {column}) is singular at the point",
                                        self.system
                                    )));
                                }
                                Ok((*row, *column, v))
                            })
                            .collect::<Result<Vec<_>>>()
                    })
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(NumericMatrices {
            dimension: self.dimension,
            values,
        })
    }

    /// The signs of the plugin's prescription polynomials at the exact real point: the
    /// cell of the point in the arrangement of the singular loci the solver knew of.
    pub fn prescription_signs(&self, point: &[Rational; 3]) -> Result<Vec<i8>> {
        self.prescriptions
            .iter()
            .map(|(polynomial, _)| Ok(crate::cache::sign(&exact_value(polynomial, &self.variables, point)?)))
            .collect()
    }
}

/// Replace every variable that `rules` names by its value.
fn substitute(expression: &Atom, rules: &BTreeMap<Atom, Atom>) -> Atom {
    expression.replace_map(|view, _, out| {
        if matches!(view, AtomView::Var(_))
            && let Some(value) = rules.get(&view.to_owned())
        {
            **out = value.clone();
        }
    })
}

/// An exact rational value of a polynomial or rational function of the coordinates.
pub fn exact_value(expression: &Atom, variables: &[Symbol], point: &[Rational; 3]) -> Result<Rational> {
    crate::symbolic_guard::enter("evaluating an exact expression of a QCD system")?;
    let rules: BTreeMap<Atom, Atom> = variables
        .iter()
        .zip(point)
        .map(|(symbol, value)| (Atom::var(*symbol), Atom::num(value.clone())))
        .collect();
    let value = substitute(expression, &rules).expand();
    match value.as_view() {
        AtomView::Num(n) => match n.get_coeff_view().to_owned() {
            Coefficient::Complex(c) if c.im.is_zero() => Ok(c.re),
            _ => Err(Error::InvalidInput(format!("{expression} is not real at the point"))),
        },
        _ => Err(Error::InvalidInput(format!(
            "{expression} is not a function of the coordinates alone"
        ))),
    }
}

/// The root values on the physical sheet (`+i0` on the radicand, the principal branch) at
/// the exact real point; an [`Error::Kinematics`] at a branch point.
pub fn root_values(
    roots: &[SquareRoot],
    variables: &[Symbol],
    point: &[Rational; 3],
    precision: Precision,
) -> Result<Vec<ComplexFloat>> {
    roots
        .iter()
        .map(|root| {
            let radicand = exact_value(&root.radicand, variables, point)?;
            if radicand.is_zero() {
                return Err(Error::Kinematics(format!(
                    "the point is a branch point of {}",
                    Atom::var(root.symbol)
                )));
            }
            let magnitude = radicand.abs().to_multi_prec_float(precision.bits).sqrt();
            let zero = Float::with_val(precision.bits, 0);
            Ok(if radicand.is_negative() {
                Complex::new(zero, magnitude)
            } else {
                Complex::new(magnitude, zero)
            })
        })
        .collect()
}

/// The sheet of every registered root that the grid's values belong to, relative to the
/// principal branch (`false` = principal). At a real point not on a branch locus the
/// `+i0` sheet is the principal one, so every entry is `false`; a branch point is an error.
pub fn physical_sheets(system: &ParsedSystem, point: &[Rational; 3]) -> Result<Vec<bool>> {
    for root in &system.roots {
        if exact_value(&root.radicand, &system.variables, point)?.is_zero() {
            return Err(Error::Kinematics(format!(
                "the point is a branch point of {}",
                Atom::var(root.symbol)
            )));
        }
    }
    Ok(vec![false; system.roots.len()])
}

/// A polynomial in the three coordinates with exact rational coefficients, evaluated in
/// plain rational arithmetic (no symbolic work, so it may run on any thread).
#[derive(Clone, Debug, PartialEq)]
pub struct ExactPolynomial {
    terms: Vec<(Rational, [u32; 3])>,
}

impl ExactPolynomial {
    /// The expanded form of `atom`, which must be a polynomial in `variables`.
    pub fn from_atom(atom: &Atom, variables: &[Symbol]) -> Result<ExactPolynomial> {
        crate::symbolic_guard::enter("expanding a polynomial of a QCD system")?;
        let bad = || Error::InvalidInput(format!("{atom} is not a polynomial in the coordinates"));
        let number = |view: AtomView<'_>| -> Option<Rational> {
            match view {
                AtomView::Num(n) => match n.get_coeff_view().to_owned() {
                    Coefficient::Complex(c) if c.im.is_zero() => Some(c.re),
                    _ => None,
                },
                _ => None,
            }
        };
        let factor = |view: AtomView<'_>, term: &mut (Rational, [u32; 3])| -> Result<()> {
            if let Some(value) = number(view) {
                term.0 = &term.0 * &value;
                return Ok(());
            }
            let (base, power) = match view {
                AtomView::Var(v) => (v.get_symbol(), 1u32),
                AtomView::Pow(p) => {
                    let (base, exponent) = p.get_base_exp();
                    let AtomView::Var(v) = base else { return Err(bad()) };
                    let exponent = number(exponent).ok_or_else(bad)?;
                    if !exponent.is_integer() || exponent.is_negative() {
                        return Err(bad());
                    }
                    let exponent: u32 = exponent.numerator().to_string().parse().map_err(|_| bad())?;
                    (v.get_symbol(), exponent)
                }
                _ => return Err(bad()),
            };
            let index = variables.iter().position(|s| *s == base).ok_or_else(bad)?;
            term.1[index] += power;
            Ok(())
        };
        let expanded = atom.expand();
        let mut terms = Vec::new();
        let mut one_term = |view: AtomView<'_>| -> Result<()> {
            let mut term = (Rational::one(), [0u32; 3]);
            match view {
                AtomView::Mul(m) => {
                    for x in m.iter() {
                        factor(x, &mut term)?;
                    }
                }
                other => factor(other, &mut term)?,
            }
            terms.push(term);
            Ok(())
        };
        match expanded.as_view() {
            AtomView::Add(a) => {
                for x in a.iter() {
                    one_term(x)?;
                }
            }
            other => one_term(other)?,
        }
        Ok(ExactPolynomial { terms })
    }

    /// The exact value at a point.
    pub fn evaluate(&self, point: &[Rational; 3]) -> Rational {
        let mut sum = Rational::zero();
        for (coefficient, exponents) in &self.terms {
            let mut term = coefficient.clone();
            for (value, &power) in point.iter().zip(exponents) {
                for _ in 0..power {
                    term = &term * value;
                }
            }
            sum = &sum + &term;
        }
        sum
    }
}

/// The radicands and the prescription polynomials of a system as [`ExactPolynomial`]s:
/// root sheets and cells of points without symbolic work.
#[derive(Clone, Debug)]
pub struct CellTable {
    /// Radicands of the registered roots, in order.
    pub radicands: Vec<ExactPolynomial>,
    /// The `+i0` prescription polynomials, in order.
    pub prescriptions: Vec<ExactPolynomial>,
}

impl CellTable {
    /// Build the table of a parsed system.
    pub fn new(system: &ParsedSystem) -> Result<CellTable> {
        Ok(CellTable {
            radicands: system
                .roots
                .iter()
                .map(|root| ExactPolynomial::from_atom(&root.radicand, &system.variables))
                .collect::<Result<_>>()?,
            prescriptions: system
                .prescriptions
                .iter()
                .map(|(polynomial, _)| ExactPolynomial::from_atom(polynomial, &system.variables))
                .collect::<Result<_>>()?,
        })
    }

    /// The physical root sheets at a real point (all principal, see [`physical_sheets`]);
    /// an [`Error::Kinematics`] at a branch point.
    pub fn sheets(&self, point: &[Rational; 3]) -> Result<Vec<bool>> {
        for (k, radicand) in self.radicands.iter().enumerate() {
            if radicand.evaluate(point).is_zero() {
                return Err(Error::Kinematics(format!("the point is a branch point of r{}", k + 1)));
            }
        }
        Ok(vec![false; self.radicands.len()])
    }

    /// The signs of the prescription polynomials at the point.
    pub fn cell(&self, point: &[Rational; 3]) -> Vec<i8> {
        self.prescriptions
            .iter()
            .map(|p| crate::cache::sign(&p.evaluate(point)))
            .collect()
    }
}

/// Numerical values of the matrices of a system at one point.
#[derive(Clone, Debug)]
pub struct NumericMatrices {
    /// Number of masters.
    pub dimension: usize,
    /// `values[v][k]`: the non-zero entries `(row, column, value)` of `A_v^(k)`.
    pub values: Vec<Vec<Vec<(usize, usize, ComplexFloat)>>>,
}

/// The result of the integrability check at one point.
#[derive(Clone, Debug, Serialize)]
pub struct IntegrabilityReport {
    /// The system.
    pub system: String,
    /// The point `(pp4, s, t)` as text.
    pub point: Vec<String>,
    /// Working precision in bits.
    pub bits: u32,
    /// Relative step of the central differences.
    pub step: f64,
    /// `worst[pair][n]`: the largest relative residual of the condition at `eps^n` for the
    /// coordinate pair (`pp4,s`, `pp4,t`, `s,t`).
    pub worst: Vec<Vec<f64>>,
    /// The largest of all residuals.
    pub max_residual: f64,
    /// Number of matrix elements of every condition that are non-zero (on either side).
    pub checked: usize,
    /// Seconds spent.
    pub seconds: f64,
}

fn to_f64(value: &Float) -> f64 {
    value.to_f64()
}

/// Check the integrability conditions `d_a A_b - d_b A_a = [A_a, A_b]` order by order in
/// `eps` (`eps^0..eps^(orders-1)`, which involve only the shipped orders) at the real
/// rational `point`, every coordinate pair, with the derivatives from central differences
/// of relative step `10^-step_digits` at `bits` binary digits.
///
/// The residual of an element is `|lhs - rhs|` divided by the sum of the magnitudes of the
/// terms that make up the element; a correct system gives about the size of the difference
/// error, `10^(-2 step_digits)`, and an incorrect one gives order one.
pub fn check_integrability(
    system: &ParsedSystem,
    point: &[Rational; 3],
    bits: u32,
    step_digits: u32,
) -> Result<IntegrabilityReport> {
    let start = std::time::Instant::now();
    let precision = Precision { bits };
    let roots = system.root_values(point, precision)?;
    let centre: [ComplexFloat; 3] = std::array::from_fn(|i| precision.rational(&point[i]));
    let at = system.evaluate(&centre, &roots, precision)?;
    // Central differences: the roots follow the radicand analytically, so they are recomputed
    // at every shifted point on the same (principal, real-point) sheet; a shift small enough
    // not to cross a branch locus keeps the sheet.
    let step = precision.tolerance(step_digits);
    // derivative[w][v][k]: d/dw of A_v^(k), entry by entry (the same expressions are
    // evaluated at both shifted points, so the entries line up).
    let mut derivative: Vec<Vec<Vec<HashMap<(usize, usize), ComplexFloat>>>> = Vec::new();
    for w in 0..3 {
        let scale = {
            let n = precision.norm(&centre[w]);
            if n > precision.real(1) { n } else { precision.real(1) }
        };
        let h = Complex::new(step.clone() * &scale, precision.real(0));
        let shifted = |sign: i64| -> Result<NumericMatrices> {
            let mut p = centre.clone();
            p[w] = if sign > 0 { precision.add(&p[w], &h) } else { precision.sub(&p[w], &h) };
            let exact: [Rational; 3] = std::array::from_fn(|i| p[i].re.to_rational());
            let r = root_values(&system.roots, &system.variables, &exact, precision)?;
            system.evaluate(&p, &r, precision)
        };
        let (plus, minus) = (shifted(1)?, shifted(-1)?);
        let two_h = precision.mul(&h, &precision.i(2));
        let orders = plus
            .values
            .iter()
            .zip(&minus.values)
            .map(|(up, down)| {
                up.iter()
                    .zip(down)
                    .map(|(a, b)| {
                        a.iter()
                            .zip(b)
                            .map(|((row, column, x), (_, _, y))| {
                                ((*row, *column), precision.div(&precision.sub(x, y), &two_h))
                            })
                            .collect()
                    })
                    .collect()
            })
            .collect();
        derivative.push(orders);
    }
    let pairs = [(0usize, 1usize), (0, 2), (1, 2)];
    let mut worst = Vec::new();
    let mut checked = 0usize;
    let mut max_residual = 0f64;
    let d = system.dimension;
    for &(a, b) in &pairs {
        let mut per_order = Vec::new();
        for n in 0..system.orders {
            // lhs = d_a A_b^(n) - d_b A_a^(n); rhs = sum_j [A_a^(j), A_b^(n-j)]
            let mut residual: HashMap<(usize, usize), (ComplexFloat, Float)> = HashMap::new();
            let zero = || (precision.zero(), precision.real(0));
            for (key, x) in &derivative[a][b][n] {
                let slot = residual.entry(*key).or_insert_with(zero);
                slot.0 = precision.add(&slot.0, x);
                slot.1 = slot.1.clone() + &precision.norm(x);
            }
            for (key, x) in &derivative[b][a][n] {
                let slot = residual.entry(*key).or_insert_with(zero);
                slot.0 = precision.sub(&slot.0, x);
                slot.1 = slot.1.clone() + &precision.norm(x);
            }
            for j in 0..=n {
                // subtract A_a^(j) A_b^(n-j) - A_b^(n-j) A_a^(j)
                let left = &at.values[a][j];
                let right = &at.values[b][n - j];
                let mut rows_b: Vec<Vec<(usize, &ComplexFloat)>> = vec![Vec::new(); d];
                for (row, column, v) in right {
                    rows_b[*row].push((*column, v));
                }
                let mut rows_a: Vec<Vec<(usize, &ComplexFloat)>> = vec![Vec::new(); d];
                for (row, column, v) in left {
                    rows_a[*row].push((*column, v));
                }
                for (product_sign, first, second) in [(1i64, left, &rows_b), (-1, right, &rows_a)] {
                    for (row, middle, x) in first {
                        for (column, y) in &second[*middle] {
                            let product = precision.mul(x, y);
                            let slot = residual.entry((*row, *column)).or_insert_with(zero);
                            slot.1 = slot.1.clone() + &precision.norm(&product);
                            slot.0 = if product_sign > 0 {
                                precision.sub(&slot.0, &product)
                            } else {
                                precision.add(&slot.0, &product)
                            };
                        }
                    }
                }
            }
            let mut largest = 0f64;
            for (value, scale) in residual.values() {
                let s = to_f64(scale);
                if s == 0.0 {
                    continue;
                }
                checked += 1;
                let r = to_f64(&precision.norm(value)) / s;
                if !(r <= largest) {
                    largest = r;
                }
            }
            max_residual = max_residual.max(largest);
            per_order.push(largest);
        }
        worst.push(per_order);
    }
    Ok(IntegrabilityReport {
        system: system.system.name().to_owned(),
        point: point.iter().map(|v| v.to_string()).collect(),
        bits,
        step: 10f64.powi(-(step_digits as i32)),
        worst,
        max_residual,
        checked,
        seconds: start.elapsed().as_secs_f64(),
    })
}

/// `W^(k) = sum_v v A_v^(k)` at a point, as sparse numerical matrices per order.
pub fn weight_matrix(
    matrices: &NumericMatrices,
    point: &[ComplexFloat],
    precision: Precision,
) -> Vec<BTreeMap<(usize, usize), ComplexFloat>> {
    let orders = matrices.values.iter().map(Vec::len).max().unwrap_or(0);
    let mut out = vec![BTreeMap::new(); orders];
    for (v, per_order) in matrices.values.iter().enumerate() {
        for (k, entries) in per_order.iter().enumerate() {
            for (row, column, value) in entries {
                let term = precision.mul(&point[v], value);
                let slot = out[k]
                    .entry((*row, *column))
                    .or_insert_with(|| precision.zero());
                *slot = precision.add(slot, &term);
            }
        }
    }
    out
}

/// The derivative with respect to the loop mass squared at `m^2 = 1` of a system with
/// masters of weight `(m^2)^(-L eps)`: `A_(m^2)^(k) = -L delta_(k,1) 1 - W^(k)` with
/// `W = sum_v v A_v` ([`weight_matrix`]).
pub fn mass_derivative(
    system: &ParsedSystem,
    matrices: &NumericMatrices,
    point: &[ComplexFloat; 3],
    precision: Precision,
) -> Vec<BTreeMap<(usize, usize), ComplexFloat>> {
    let mut out = weight_matrix(matrices, point, precision);
    for order in out.iter_mut() {
        for value in order.values_mut() {
            *value = precision.neg(value);
        }
    }
    if out.len() > 1 {
        let shift = precision.i(-(system.system.loops() as i64));
        for i in 0..system.dimension {
            let slot = out[1].entry((i, i)).or_insert_with(|| precision.zero());
            *slot = precision.add(slot, &shift);
        }
    }
    out
}

/// The result of an Euler-identity check `sum_v v A_v^(k) = expected^(k)`.
#[derive(Clone, Debug, Serialize)]
pub struct EulerReport {
    /// Largest deviation `|W^(k)_(ij) - expected^(k)_(ij)|` divided by the sum of the
    /// magnitudes of the terms `|v A_v^(k)_(ij)|` (or 1 where all terms vanish).
    pub max_deviation: f64,
    /// Largest `|W^(k)_(ij)|` relative to its terms over all elements: how far the
    /// matrices are from scale free.
    pub max_weight: f64,
    /// Number of elements compared.
    pub elements: usize,
}

/// Compare `sum_v v A_v^(k)` with `expected(k, i, j)` at a numerical point.
pub fn check_euler_identity(
    matrices: &NumericMatrices,
    point: &[ComplexFloat],
    precision: Precision,
    expected: impl Fn(usize, usize, usize) -> i64,
) -> EulerReport {
    let weight = weight_matrix(matrices, point, precision);
    let mut scale: Vec<BTreeMap<(usize, usize), f64>> = vec![BTreeMap::new(); weight.len()];
    for (v, per_order) in matrices.values.iter().enumerate() {
        for (k, entries) in per_order.iter().enumerate() {
            for (row, column, value) in entries {
                *scale[k].entry((*row, *column)).or_insert(0.0) +=
                    to_f64(&precision.norm(&precision.mul(&point[v], value)));
            }
        }
    }
    let (mut max_deviation, mut max_weight, mut elements) = (0f64, 0f64, 0usize);
    for (k, order) in weight.iter().enumerate() {
        for i in 0..matrices.dimension {
            for j in 0..matrices.dimension {
                let value = order.get(&(i, j)).cloned().unwrap_or_else(|| precision.zero());
                let target = expected(k, i, j);
                let s = scale[k].get(&(i, j)).copied().unwrap_or(0.0).max(1.0);
                if target == 0 && !order.contains_key(&(i, j)) {
                    continue;
                }
                elements += 1;
                let deviation =
                    to_f64(&precision.norm(&precision.sub(&value, &precision.i(target)))) / s;
                max_deviation = max_deviation.max(deviation);
                max_weight = max_weight.max(to_f64(&precision.norm(&value)) / s);
            }
        }
    }
    EulerReport {
        max_deviation,
        max_weight,
        elements,
    }
}

/// Parse a document exported from the plugin (any system, including the two-mass `He`
/// system that the shipped data leaves out) into numerical matrices at a real point given
/// as `name -> value`, with principal (`+i0`) roots: for checks of exports that are not
/// shipped. Returns the coordinate values in the order of the export's variables too.
pub fn evaluate_export(
    export: &serde_json::Value,
    point: &BTreeMap<String, Rational>,
    bits: u32,
    namespace: &str,
) -> Result<(NumericMatrices, Vec<ComplexFloat>)> {
    crate::symbolic_guard::enter("evaluating an exported differential-equation system")?;
    let precision = Precision { bits };
    let bad = |what: &str| Error::InvalidInput(format!("system export: {what}"));
    let parse = |text: &str| -> Result<Atom> {
        Atom::parse(text, namespace.to_owned(), Default::default())
            .map_err(|error| bad(&format!("cannot parse '{text}': {error}")))
    };
    let variables: Vec<String> = export["variables"]
        .as_array()
        .ok_or_else(|| bad("variables"))?
        .iter()
        .map(|v| v.as_str().unwrap_or_default().to_owned())
        .collect();
    let dimension = export["masters"].as_array().ok_or_else(|| bad("masters"))?.len();
    let mut map: HashMap<Atom, ComplexFloat> = HashMap::new();
    let mut rules = BTreeMap::new();
    let mut coordinates = Vec::new();
    for name in &variables {
        let value = point.get(name).ok_or_else(|| bad(&format!("no value for {name}")))?;
        let atom = parse(name)?;
        rules.insert(atom.clone(), Atom::num(value.clone()));
        coordinates.push(precision.rational(value));
        map.insert(atom, precision.rational(value));
    }
    for root in export["radicands"].as_array().ok_or_else(|| bad("radicands"))? {
        let symbol = parse(root["symbol"].as_str().ok_or_else(|| bad("root"))?)?;
        let radicand = substitute(
            &parse(root["radicand"].as_str().ok_or_else(|| bad("radicand"))?)?,
            &rules,
        )
        .expand();
        let value = match radicand.as_view() {
            AtomView::Num(n) => match n.get_coeff_view().to_owned() {
                Coefficient::Complex(c) if c.im.is_zero() && !c.re.is_zero() => c.re,
                _ => return Err(Error::Kinematics("branch point or complex radicand".into())),
            },
            _ => return Err(bad("radicand does not depend on the coordinates alone")),
        };
        let magnitude = value.abs().to_multi_prec_float(bits).sqrt();
        let zero = Float::with_val(bits, 0);
        map.insert(
            symbol,
            if value.is_negative() {
                Complex::new(zero, magnitude)
            } else {
                Complex::new(magnitude, zero)
            },
        );
    }
    let orders = export["eps_orders"].as_array().ok_or_else(|| bad("eps_orders"))?.len();
    let mut values = vec![vec![Vec::new(); orders]; variables.len()];
    for matrix in export["matrices"].as_array().ok_or_else(|| bad("matrices"))? {
        let v = variables
            .iter()
            .position(|name| matrix["variable"].as_str() == Some(name))
            .ok_or_else(|| bad("matrix variable"))?;
        let k = matrix["eps_order"].as_u64().ok_or_else(|| bad("order"))? as usize;
        for entry in matrix["entries"].as_array().ok_or_else(|| bad("entries"))? {
            let value: ComplexFloat = parse(entry[2].as_str().ok_or_else(|| bad("entry"))?)?
                .evaluate_with_prec(&map, bits)
                .map_err(|error| bad(&error.to_string()))?;
            values[v][k].push((
                entry[0].as_u64().unwrap_or(1) as usize - 1,
                entry[1].as_u64().unwrap_or(1) as usize - 1,
                value,
            ));
        }
    }
    Ok((NumericMatrices { dimension, values }, coordinates))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::masters::test_support::symbolic;

    const ONE_LOOP_FINGERPRINT: &str =
        "a2ee236a5747a9b64458485c7c7ff0559e0a5c298adaf1be5c0e600a03d218d6";
    const TWO_LOOP_FINGERPRINT: &str =
        "6a32a113bdab4f7a02abc084baa02f6082fe0013e1487c671bac4332ae86cf6c";

    fn rational(n: i64, d: i64) -> Rational {
        Rational::from((n, d))
    }

    #[test]
    fn shipped_documents_have_the_expected_shape_and_fingerprints() {
        for system in System::ALL {
            let document = system.document().unwrap();
            assert_eq!(document.masters.len(), system.dimension());
            assert_eq!(document.roots.len(), system.root_count());
            assert_eq!(document.orders, ORDERS);
            assert_eq!(document.prescriptions.len(), 35);
            assert_eq!(System::parse(&document.system).unwrap(), system);
        }
        assert_eq!(System::OneLoop.fingerprint().unwrap(), ONE_LOOP_FINGERPRINT);
        assert_eq!(System::TwoLoop.fingerprint().unwrap(), TWO_LOOP_FINGERPRINT);
        // Non-zero counts of the plugin's sessions (design check C1 a).
        let two = System::TwoLoop.document().unwrap();
        let counts: Vec<usize> = (0..ORDERS).map(|k| two.nonzero("s", k)).collect();
        assert_eq!(counts, [583, 6970, 1701, 1504, 1506, 1504]);
        let one = System::OneLoop.document().unwrap();
        for variable in ["pp4", "s", "t"] {
            for k in 0..ORDERS {
                assert_eq!(one.nonzero(variable, k) > 0, k == 1, "the one-loop system is in eps form");
            }
        }
        assert_eq!(one.masters[13], MasterLabel("1L".into(), 9, 4));
    }

    #[test]
    fn fingerprint_follows_the_mathematics_only() {
        let document = System::OneLoop.document().unwrap().clone();
        let mut relabelled = document.clone();
        relabelled.provenance.session = "other text".into();
        relabelled.description = "other text".into();
        assert_eq!(relabelled.fingerprint(), document.fingerprint());
        let mut changed = document.clone();
        changed.matrices.get_mut("s").unwrap()[1][0].2 = "2".into();
        assert_ne!(changed.fingerprint(), document.fingerprint());
        let mut reordered = document.clone();
        reordered.matrices.get_mut("t").unwrap()[1].reverse();
        assert_eq!(reordered.fingerprint(), document.fingerprint());
        let packed = document.to_gzip().unwrap();
        assert_eq!(SystemDocument::from_gzip(&packed).unwrap(), document);
    }

    #[test]
    fn invalid_documents_are_refused() {
        let document = System::OneLoop.document().unwrap().clone();
        let mut wrong = document.clone();
        wrong.matrices.get_mut("s").unwrap()[1].push(MatrixEntry(14, 0, "1".into()));
        assert!(wrong.validate().is_err());
        let mut twice = document.clone();
        let entry = twice.matrices["s"][1][0].clone();
        twice.matrices.get_mut("s").unwrap()[1].push(entry);
        assert!(twice.validate().is_err());
        let mut schema = document.clone();
        schema.schema = "other".into();
        assert!(schema.validate().is_err());
    }

    #[test]
    fn one_loop_system_is_integrable_and_a_corrupted_one_is_not() {
        symbolic(|| {
        let parsed = ParsedSystem::load(System::OneLoop, "pp_hj_test_1l").unwrap();
        let point = [rational(12, 23), rational(33_000_001, 1_000_000), rational(-9_500_003, 1_000_000)];
        let report = check_integrability(&parsed, &point, 384, 30).unwrap();
        assert!(report.max_residual < 1e-50, "{report:?}");
        assert!(report.checked > 100);
        // Change one entry: integrability must fail visibly.
        let mut document = System::OneLoop.document().unwrap().clone();
        document.matrices.get_mut("s").unwrap()[1][3].2 = "(2+s)^(-1)".into();
        let corrupted = document.parse("pp_hj_test_1l_bad").unwrap();
        let report = check_integrability(&corrupted, &point, 384, 30).unwrap();
        assert!(report.max_residual > 1e-3, "{report:?}");
            });
    }

    #[test]
    fn kinematic_system_and_roots() {
        symbolic(|| {
        let parsed = ParsedSystem::load(System::OneLoop, "pp_hj_test_1l_k").unwrap();
        let kinematic = parsed.kinematic_system();
        kinematic.validate().unwrap();
        assert_eq!(kinematic.derivatives.len(), 3);
        assert_eq!(kinematic.roots.len(), 11);
        let precision = Precision { bits: 128 };
        // Physical top-mass point: s > 4, t < 0, 0 < pp4 < 4.
        let point = [rational(12, 23), rational(40, 1), rational(-10, 1)];
        let roots = parsed.root_values(&point, precision).unwrap();
        // r1 = sqrt(pp4) > 0, r3 = sqrt(t) = +i sqrt(10), r4 = sqrt(pp4 - 4) = +i sqrt(...).
        assert!(roots[0].im.to_f64() == 0.0 && roots[0].re.to_f64() > 0.0);
        assert!(roots[2].re.to_f64() == 0.0 && (roots[2].im.to_f64() - 10f64.sqrt()).abs() < 1e-12);
        assert!(roots[3].re.to_f64() == 0.0 && roots[3].im.to_f64() > 0.0);
        assert_eq!(physical_sheets(&parsed, &point).unwrap(), vec![false; 11]);
        // s = 4 is a branch point of r5 = sqrt(s - 4).
        let branch = [rational(12, 23), rational(4, 1), rational(-10, 1)];
        assert!(matches!(physical_sheets(&parsed, &branch), Err(Error::Kinematics(_))));
        let signs = parsed.prescription_signs(&point).unwrap();
        assert_eq!(signs.len(), 35);
        assert!(signs.iter().all(|s| *s != 0));
            });
    }

    #[test]
    fn mass_derivative_has_the_weight_on_the_diagonal() {
        symbolic(|| {
        let parsed = ParsedSystem::load(System::OneLoop, "pp_hj_test_1l_m").unwrap();
        let precision = Precision { bits: 128 };
        let point = [rational(12, 23), rational(40, 1), rational(-10, 1)];
        let roots = parsed.root_values(&point, precision).unwrap();
        let numeric: [ComplexFloat; 3] = std::array::from_fn(|i| precision.rational(&point[i]));
        let matrices = parsed.evaluate(&numeric, &roots, precision).unwrap();
        let derivative = mass_derivative(&parsed, &matrices, &numeric, precision);
        // Master 1 is the tadpole: no kinematic dependence, so its mass derivative is
        // the weight alone, -eps.
        let tadpole = &derivative[1][&(0, 0)];
        assert!((tadpole.re.to_f64() + 1.0).abs() < 1e-30 && tadpole.im.to_f64().abs() < 1e-30);
        assert!(derivative[1].keys().filter(|(row, _)| *row == 0).count() == 1);
            });
    }

    /// The two-loop integrability check (about 20 s in a release build).
    #[test]
    #[ignore = "slow: run with --ignored in a release build"]
    fn two_loop_system_is_integrable() {
        symbolic(|| {
        let parsed = ParsedSystem::load(System::TwoLoop, "pp_hj_test_2l").unwrap();
        let point = [rational(12, 23), rational(33_000_001, 1_000_000), rational(-9_500_003, 1_000_000)];
        let report = check_integrability(&parsed, &point, 320, 35).unwrap();
        assert!(report.max_residual < 1e-45, "{report:?}");
        assert!(report.checked > 50_000);
            });
    }
}
