//! Compatibility with the old MadGraph standalone output: the `check` phase-space point,
//! Fortran number formats, `generate` commands with squared-order constraints and the
//! split-order listing, and `param_card.dat`.
//!
//! # The `check` point
//!
//! MadGraph's standalone driver `check_sa.f` (the plugin's `check_sa_splitOrders.f`)
//! evaluated the matrix element at one point produced by RAMBO at `sqrt(s) = 1000` GeV
//! with the random-number generator RANMAR seeded with `(1802, 9373)`. [`check_point`]
//! reproduces that generator operation by operation in binary64, so the momenta and the
//! invariants the old code printed are recovered (tested: `t` agrees with the value the
//! old code passed to its form-factor scripts, `-2.95745822106593405e+05`, in all 17
//! printed digits). [`try_check_point`] is the same for a user-given Higgs mass: it
//! returns an error unless `0 <= mH < 1000` GeV.
//!
//! # Squared split orders
//!
//! For a `generate` command such as `g g > H g GGGHEFT^2==1 GGGHEW^2==1 QCD^2==6`
//! MadGraph generated every amplitude that can enter a product satisfying the
//! constraints and printed one line per combination of the constrained ("split")
//! orders, then the sum of the combinations the constraints select:
//!
//! ```text
//!  1) Matrix element for (QCD=6 GGGHEW=2 GGGHEFT=0) =    5.8687340870758073E-008
//!  2) Matrix element for (QCD=6 GGGHEW=1 GGGHEFT=1) =    2.1698252286841051E-005
//!  3) Matrix element for (QCD=6 GGGHEW=0 GGGHEFT=2) =    2.1754014903880943E-003
//! ```
//!
//! [`split_orders`] rebuilds that listing: split orders sorted by hierarchy and model
//! order, combinations sorted by the hierarchy-weighted sum of the orders (ascending),
//! then by the order values (descending). The selection of the generated amplitudes and
//! the ordering are a reconstruction from the old outputs, not MadGraph code.

use std::collections::BTreeMap;

use super::terms::{OrderConstraint, order_hierarchy, order_rank, parse_order_constraints};
use crate::kinematics::{PhaseSpacePoint, minkowski_dot};
use crate::params::{SmInputs, decimal};
use crate::{Contribution, Error, Result};

/// The centre-of-mass energy of MadGraph's `check` driver, in GeV.
pub const CHECK_SQRT_S: f64 = 1000.0;

/// The seeds of RANMAR in MadGraph's `check` driver.
pub const RANMAR_SEEDS: (i32, i32) = (1802, 9373);

/// The Marsaglia-Zaman generator RANMAR as in MadGraph's `check_sa.f`.
struct Ranmar {
    u: [f64; 97],
    c: f64,
    cd: f64,
    cm: f64,
    i: usize,
    j: usize,
}

impl Ranmar {
    /// `RMARIN(ij, kl)`.
    fn new(ij: i32, kl: i32) -> Self {
        let mut i = (ij / 177) % 177 + 2;
        let mut j = ij % 177 + 2;
        let mut k = (kl / 169) % 178 + 1;
        let mut l = kl % 169;
        let mut u = [0.0; 97];
        for value in u.iter_mut() {
            let mut s = 0.0_f64;
            let mut t = 0.5_f64;
            for _ in 0..24 {
                let m = ((i * j) % 179 * k) % 179;
                i = j;
                j = k;
                k = m;
                l = (53 * l + 1) % 169;
                if (l * m) % 64 >= 32 {
                    s += t;
                }
                t *= 0.5;
            }
            *value = s;
        }
        Self {
            u,
            c: 362436.0 / 16777216.0,
            cd: 7654321.0 / 16777216.0,
            cm: 16777213.0 / 16777216.0,
            i: 97,
            j: 33,
        }
    }

    /// `RANMAR(RVEC)`.
    fn next(&mut self) -> f64 {
        let mut uni = self.u[self.i - 1] - self.u[self.j - 1];
        if uni < 0.0 {
            uni += 1.0;
        }
        self.u[self.i - 1] = uni;
        self.i -= 1;
        self.j -= 1;
        if self.i == 0 {
            self.i = 97;
        }
        if self.j == 0 {
            self.j = 97;
        }
        self.c -= self.cd;
        if self.c < 0.0 {
            self.c += self.cm;
        }
        uni -= self.c;
        if uni < 0.0 {
            uni += 1.0;
        }
        uni
    }

    /// `RN(IDUMMY)`: RANMAR, skipping values below `1e-16`.
    fn rn(&mut self) -> f64 {
        loop {
            let value = self.next();
            if value >= 1e-16 {
                return value;
            }
        }
    }
}

/// RAMBO for two outgoing particles of masses `masses` at energy `energy`, as in
/// `check_sa.f` (momenta `(px, py, pz, E)`, Fortran operation order).
fn rambo_two(energy: f64, masses: [f64; 2], random: &mut Ranmar) -> [[f64; 4]; 2] {
    const ACC: f64 = 1e-14;
    const ITMAX: usize = 6;
    let n = 2;
    let twopi = 8.0 * 1.0_f64.atan();
    let mut q = [[0.0_f64; 4]; 2];
    for qi in q.iter_mut() {
        let r1 = random.rn();
        let c = 2.0 * r1 - 1.0;
        let s = (1.0 - c * c).sqrt();
        let f = twopi * random.rn();
        let r1 = random.rn();
        let r2 = random.rn();
        qi[3] = -(r1 * r2).ln();
        qi[2] = qi[3] * c;
        qi[1] = qi[3] * s * f.cos();
        qi[0] = qi[3] * s * f.sin();
    }
    let mut r = [0.0_f64; 4];
    for qi in &q {
        for k in 0..4 {
            r[k] += qi[k];
        }
    }
    let rmas = (r[3] * r[3] - r[2] * r[2] - r[1] * r[1] - r[0] * r[0]).sqrt();
    let b = [-r[0] / rmas, -r[1] / rmas, -r[2] / rmas];
    let g = r[3] / rmas;
    let a = 1.0 / (1.0 + g);
    let x = energy / rmas;
    let mut p = [[0.0_f64; 4]; 2];
    for i in 0..n {
        let bq = b[0] * q[i][0] + b[1] * q[i][1] + b[2] * q[i][2];
        for k in 0..3 {
            p[i][k] = x * (q[i][k] + b[k] * (q[i][3] + a * bq));
        }
        p[i][3] = x * (g * q[i][3] + bq);
    }
    // Massive particles: rescale the momenta.
    let mut xmt = 0.0;
    for mass in masses {
        xmt += mass.abs();
    }
    if masses.iter().all(|&m| m == 0.0) {
        return p;
    }
    let xmax = (1.0 - (xmt / energy) * (xmt / energy)).sqrt();
    let xm2 = [masses[0] * masses[0], masses[1] * masses[1]];
    let p2 = [p[0][3] * p[0][3], p[1][3] * p[1][3]];
    let mut iterations = 0;
    let mut x = xmax;
    let accuracy = energy * ACC;
    let mut e = [0.0_f64; 2];
    loop {
        let mut f0 = -energy;
        let mut g0 = 0.0;
        let x2 = x * x;
        for i in 0..n {
            e[i] = (xm2[i] + x2 * p2[i]).sqrt();
            f0 += e[i];
            g0 += p2[i] / e[i];
        }
        if f0.abs() <= accuracy {
            break;
        }
        iterations += 1;
        if iterations > ITMAX {
            break;
        }
        x -= f0 / (x * g0);
    }
    for i in 0..n {
        for k in 0..3 {
            p[i][k] *= x;
        }
        p[i][3] = e[i];
    }
    p
}

/// The phase-space point of MadGraph's standalone `check` driver for `g g > H g` at a
/// Higgs mass `mh`: incoming gluons along `+z` and `-z` with 500 GeV each, and the
/// outgoing Higgs and gluon from RAMBO with RANMAR seeded `(1802, 9373)`, in MadGraph
/// order `(p1, p2, pH, pg)`, each `(E, px, py, pz)`.
///
/// # Errors
/// [`Error::InvalidInput`] unless `mh` is finite and `0 <= mh < CHECK_SQRT_S` (the
/// Higgs must be producible at `sqrt(s) = 1000` GeV; RAMBO would return NaN momenta).
pub fn try_check_point(mh: f64) -> Result<PhaseSpacePoint<f64>> {
    if !(mh.is_finite() && (0.0..CHECK_SQRT_S).contains(&mh)) {
        return Err(Error::InvalidInput(format!(
            "the check point needs a Higgs mass 0 <= mH < {CHECK_SQRT_S} GeV (sqrt(s) of \
             MadGraph's check driver), got {mh}"
        )));
    }
    Ok(check_point_unchecked(mh))
}

/// [`try_check_point`] for a Higgs mass known to be valid (such as that of
/// [`crate::params::Parameters`] in the physical range).
///
/// # Panics
/// Unless `mh` is finite and `0 <= mh < CHECK_SQRT_S`; use [`try_check_point`] for
/// user input.
pub fn check_point(mh: f64) -> PhaseSpacePoint<f64> {
    match try_check_point(mh) {
        Ok(point) => point,
        Err(error) => panic!("{error}"),
    }
}

fn check_point_unchecked(mh: f64) -> PhaseSpacePoint<f64> {
    let energy = CHECK_SQRT_S;
    // GET_MOMENTA with massless incoming particles.
    let etot2 = energy * energy;
    let momentum = ((etot2 * etot2) / (4.0 * etot2)).sqrt();
    let mut random = Ranmar::new(RANMAR_SEEDS.0, RANMAR_SEEDS.1);
    let out = rambo_two(energy, [mh, 0.0], &mut random);
    let four = |p: [f64; 4]| [p[3], p[0], p[1], p[2]];
    PhaseSpacePoint::new(
        [momentum, 0.0, 0.0, momentum],
        [momentum, 0.0, 0.0, -momentum],
        four(out[0]),
        four(out[1]),
    )
}

/// The `check` point of `g g > H` at a Higgs mass `mh`: `p1 = (mh/2, 0, 0, mh/2)`,
/// `p2 = (mh/2, 0, 0, -mh/2)`, `pH = (mh, 0, 0, 0)`.
pub fn check_point_ggh(mh: f64) -> [[f64; 4]; 3] {
    [
        [mh / 2.0, 0.0, 0.0, mh / 2.0],
        [mh / 2.0, 0.0, 0.0, -mh / 2.0],
        [mh, 0.0, 0.0, 0.0],
    ]
}

/// A REAL*8 number as gfortran's list-directed output writes it (`write(*,*) x`): 17
/// significant digits, `F` editing for `0.1 <= |x| < 1e17` (followed by five blanks),
/// `E` editing with a three-digit exponent otherwise, in a field that starts with three
/// blanks (two before a minus sign).
pub fn fortran_real(x: f64) -> String {
    if !x.is_finite() {
        let text = if x.is_nan() {
            "NaN"
        } else if x > 0.0 {
            "Infinity"
        } else {
            "-Infinity"
        };
        return format!("{text:>26}");
    }
    let sign = if x.is_sign_negative() && x != 0.0 {
        "  -"
    } else {
        "   "
    };
    if x == 0.0 {
        return format!("{sign}0.0000000000000000     ");
    }
    let formatted = format!("{:.16e}", x.abs());
    let (mantissa, exponent) = formatted.split_once('e').expect("exponent form");
    let exponent: i32 = exponent.parse().expect("integer exponent");
    if (-1..=16).contains(&exponent) {
        let decimals = (16 - exponent) as usize;
        format!("{sign}{:.*}     ", decimals, x.abs())
    } else {
        let exponent_sign = if exponent < 0 { '-' } else { '+' };
        format!("{sign}{mantissa}E{exponent_sign}{:03}", exponent.abs())
    }
}

/// A number in the Fortran edit descriptor `E15.7` (`0.5078238E+03`), right-aligned in 15
/// characters.
pub fn fortran_e15_7(x: f64) -> String {
    let body = if x == 0.0 {
        "0.0000000E+00".to_string()
    } else {
        let formatted = format!("{:.6e}", x.abs());
        let (mantissa, exponent) = formatted.split_once('e').expect("exponent form");
        let exponent: i32 = exponent.parse::<i32>().expect("integer exponent") + 1;
        let digits: String = mantissa.chars().filter(|c| c.is_ascii_digit()).collect();
        let sign = if x < 0.0 { "-" } else { "" };
        let exponent_text = if exponent.abs() <= 99 {
            format!(
                "E{}{:02}",
                if exponent < 0 { '-' } else { '+' },
                exponent.abs()
            )
        } else {
            format!(
                "{}{:03}",
                if exponent < 0 { '-' } else { '+' },
                exponent.abs()
            )
        };
        format!("{sign}0.{digits}{exponent_text}")
    };
    format!("{body:>15}")
}

/// The momentum table of the old `check` output for the given momenta `(E, px, py, pz)`,
/// one line per particle in the format `(i2,1x,5e15.7)` with the mass
/// `sqrt(|p.p|)` last, framed as `check_sa.f` frames it.
pub fn momentum_table(momenta: &[[f64; 4]]) -> String {
    let mut out = String::new();
    out.push('\n');
    out.push_str(" Phase space point:\n");
    out.push('\n');
    out.push_str(" -----------------------------\n");
    out.push_str(" n   E   px   py   pz   m \n");
    for (index, p) in momenta.iter().enumerate() {
        let mass = minkowski_dot(p, p).abs().sqrt();
        out.push_str(&format!(
            "{:>2} {}{}{}{}{}\n",
            index + 1,
            fortran_e15_7(p[0]),
            fortran_e15_7(p[1]),
            fortran_e15_7(p[2]),
            fortran_e15_7(p[3]),
            fortran_e15_7(mass)
        ));
    }
    out.push_str(" -----------------------------\n");
    out
}

/// One line ` n) Matrix element for (label) = value` of the old `check` output.
pub fn matrix_element_line(index: usize, label: &str, value: f64) -> String {
    format!(
        " {index}) Matrix element for ({label}) = {}",
        fortran_real(value)
    )
}

/// The closing lines of the old `check` output: the selection notice, an empty line (the
/// old driver printed its list of selected combinations there, which was empty) and
/// ` Total Matrix element = value  GeV^ n` with `n = -(2 nexternal - 8)`.
pub fn total_lines(total: f64, external: usize) -> String {
    let power = 8 - 2 * external as i64;
    format!(
        " Selected squared coupling orders combination for the sum below:\n\n Total Matrix element = {}  GeV^{power:>12}\n",
        fortran_real(total)
    )
}

/// The two processes of the old plugin.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Process {
    /// `g g > H g`.
    GgHg,
    /// `g g > H`.
    GgH,
}

impl Process {
    /// Number of external particles.
    pub fn external(self) -> usize {
        match self {
            Process::GgHg => 4,
            Process::GgH => 3,
        }
    }

    /// The process as MadGraph wrote it.
    pub fn label(self) -> &'static str {
        match self {
            Process::GgHg => "g g > H g",
            Process::GgH => "g g > H",
        }
    }
}

/// An amplitude of one of the old processes with its coupling orders.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Amplitude {
    /// Name, e.g. `HEFT` or `EW two-loop (W)`.
    pub name: &'static str,
    /// Coupling orders of the amplitude (orders not listed are zero).
    pub orders: &'static [(&'static str, u32)],
}

impl Amplitude {
    /// The order `order` of the amplitude.
    pub fn order(&self, order: &str) -> u32 {
        self.orders
            .iter()
            .find(|(name, _)| *name == order)
            .map_or(0, |(_, value)| *value)
    }
}

/// The amplitudes of `g g > H g`, in the order of [`GGHG_CONTRIBUTIONS`].
pub const GGHG_AMPLITUDES: [Amplitude; 4] = [
    Amplitude {
        name: "HEFT",
        orders: &[("GGGHEFT", 1), ("QCD", 3), ("QED", 1)],
    },
    Amplitude {
        name: "top",
        orders: &[("GGGHQCD", 1), ("QCD", 3), ("QED", 1)],
    },
    Amplitude {
        name: "W",
        orders: &[("GGGHEW", 1), ("QCD", 3), ("QED", 3), ("WW", 1)],
    },
    Amplitude {
        name: "Z",
        orders: &[("GGGHEW", 1), ("QCD", 3), ("QED", 3), ("ZZ", 1)],
    },
];

/// The contributions of the amplitudes of [`GGHG_AMPLITUDES`].
pub const GGHG_CONTRIBUTIONS: [Contribution; 4] = [
    Contribution::Heft,
    Contribution::TopLoop,
    Contribution::EwW,
    Contribution::EwZ,
];

/// The amplitudes of `g g > H` (`UFO_model_gggH/couplings.py`): HEFT at tree level and
/// one loop, and the electroweak two- and three-loop amplitudes of each boson.
pub const GGH_AMPLITUDES: [Amplitude; 6] = [
    Amplitude {
        name: "HEFT tree",
        orders: &[("GGHEFT", 1), ("QCD", 2), ("QED", 1)],
    },
    Amplitude {
        name: "HEFT one loop",
        orders: &[("GGHEFT", 1), ("QCD", 4), ("QED", 1)],
    },
    Amplitude {
        name: "EW two loops (W)",
        orders: &[("GGHEW", 1), ("QCD", 2), ("QED", 3), ("WW", 1)],
    },
    Amplitude {
        name: "EW two loops (Z)",
        orders: &[("GGHEW", 1), ("QCD", 2), ("QED", 3), ("ZZ", 1)],
    },
    Amplitude {
        name: "EW three loops (W)",
        orders: &[("GGHEW", 1), ("QCD", 4), ("QED", 3), ("WW", 1)],
    },
    Amplitude {
        name: "EW three loops (Z)",
        orders: &[("GGHEW", 1), ("QCD", 4), ("QED", 3), ("ZZ", 1)],
    },
];

/// The amplitudes of a process.
pub fn amplitudes(process: Process) -> &'static [Amplitude] {
    match process {
        Process::GgHg => &GGHG_AMPLITUDES,
        Process::GgH => &GGH_AMPLITUDES,
    }
}

/// Parse a `generate` command of the old plugin, e.g.
/// `generate g g > H g GGGHEFT^2==1 GGGHEW^2==1 QCD^2==6`; the word `generate` and the
/// process are optional (the default process is `g g > H g`).
///
/// # Errors
/// [`Error::InvalidInput`] for another process, or as [`parse_order_constraints`].
pub fn parse_process(text: &str) -> Result<(Process, Vec<OrderConstraint>)> {
    let mut tokens: Vec<&str> = text.split_whitespace().collect();
    if tokens
        .first()
        .is_some_and(|t| t.eq_ignore_ascii_case("generate"))
    {
        tokens.remove(0);
    }
    let split = tokens
        .iter()
        .position(|t| t.contains('='))
        .unwrap_or(tokens.len());
    let particles: Vec<String> = tokens[..split]
        .iter()
        .map(|t| t.to_ascii_lowercase())
        .collect();
    let process = match particles
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        [] | ["g", "g", ">", "h", "g"] => Process::GgHg,
        ["g", "g", ">", "h"] => Process::GgH,
        other => {
            return Err(Error::InvalidInput(format!(
                "unsupported process '{}': the old plugin computed g g > H g and g g > H",
                other.join(" ")
            )));
        }
    };
    let constraints = parse_order_constraints(&tokens[split..].join(" "))?;
    Ok((process, constraints))
}

/// One line of the split-order listing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SplitOrderEntry {
    /// The values of the split orders, in the order of [`SplitOrders::orders`].
    pub values: Vec<u32>,
    /// The label the old output printed, e.g. `QCD=6 GGGHEW=2 GGGHEFT=0`.
    pub label: String,
    /// The products of amplitudes (indices into [`amplitudes`], first `<=` second) that
    /// add up to this entry: `|A_i|^2` for `i == j`, `2 Re(A_i conj A_j)` otherwise.
    pub pairs: Vec<(usize, usize)>,
    /// Whether the constraints select this entry (it enters the total).
    pub chosen: bool,
}

/// The split-order listing of a `generate` command (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SplitOrders {
    /// The process.
    pub process: Process,
    /// The constraints.
    pub constraints: Vec<OrderConstraint>,
    /// The split orders (the constrained orders), in MadGraph's order.
    pub orders: Vec<&'static str>,
    /// The generated amplitudes (indices into [`amplitudes`]).
    pub generated: Vec<usize>,
    /// The entries, in MadGraph's order.
    pub entries: Vec<SplitOrderEntry>,
}

/// The split-order listing of `process` under `constraints`.
///
/// # Errors
/// [`Error::InvalidInput`] when no product of amplitudes satisfies the constraints.
pub fn split_orders(process: Process, constraints: &[OrderConstraint]) -> Result<SplitOrders> {
    let list = amplitudes(process);
    let satisfies = |i: usize, j: usize| {
        constraints.iter().all(|constraint| {
            list[i].order(constraint.order) + list[j].order(constraint.order) == constraint.value
        })
    };
    let mut generated = Vec::new();
    for i in 0..list.len() {
        if (0..list.len()).any(|j| satisfies(i, j)) {
            generated.push(i);
        }
    }
    if generated.is_empty() {
        let text: Vec<String> = constraints.iter().map(ToString::to_string).collect();
        return Err(Error::InvalidInput(format!(
            "the coupling orders '{}' select no product of {} amplitudes",
            text.join(" "),
            process.label()
        )));
    }
    let mut orders: Vec<&'static str> = constraints.iter().map(|c| c.order).collect();
    orders.sort_by_key(|order| order_rank(order));
    orders.dedup();
    let mut groups: BTreeMap<Vec<u32>, Vec<(usize, usize)>> = BTreeMap::new();
    for (position, &i) in generated.iter().enumerate() {
        for &j in &generated[position..] {
            let values: Vec<u32> = orders
                .iter()
                .map(|order| list[i].order(order) + list[j].order(order))
                .collect();
            groups.entry(values).or_default().push((i, j));
        }
    }
    let mut entries: Vec<SplitOrderEntry> = groups
        .into_iter()
        .map(|(values, pairs)| {
            let label = orders
                .iter()
                .zip(&values)
                .map(|(order, value)| format!("{order}={value}"))
                .collect::<Vec<_>>()
                .join(" ");
            let chosen = constraints.iter().all(|constraint| {
                orders
                    .iter()
                    .position(|order| *order == constraint.order)
                    .is_some_and(|k| values[k] == constraint.value)
            });
            SplitOrderEntry {
                values,
                label,
                pairs,
                chosen,
            }
        })
        .collect();
    let weight = |values: &[u32]| -> u64 {
        orders
            .iter()
            .zip(values)
            .map(|(order, &value)| u64::from(order_hierarchy(order)) * u64::from(value))
            .sum()
    };
    entries.sort_by(|a, b| {
        weight(&a.values)
            .cmp(&weight(&b.values))
            .then_with(|| b.values.cmp(&a.values))
    });
    Ok(SplitOrders {
        process,
        constraints: constraints.to_vec(),
        orders,
        generated,
        entries,
    })
}

/// What a `param_card.dat` sets: the Standard Model inputs plus the old plugin's
/// settings of the `g g > H` pieces.
#[derive(Clone, Debug, PartialEq)]
pub struct ParamCard {
    /// The inputs: `aEWM1`, `Gf`, `aS` from `Block SMINPUTS` (1, 2, 3), `MT`, `MZ`, `MH`
    /// from `Block MASS` (6, 23, 25) and `ymt` from `Block YUKAWA` (6); inputs the card
    /// lacks keep the values of the base inputs. `MB` (`Block MASS` 5) and `ymb`
    /// (`Block YUKAWA` 5) are read when present (zero allowed: no bottom loop or Yukawa
    /// coupling) and never reported missing.
    pub inputs: SmInputs,
    /// `MU_R` of `Block LOOP` (1), if present: the renormalisation scale of the
    /// `g g > H` pieces and the default one of the QCD pieces.
    pub mu_r: Option<f64>,
    /// `PPHJ_nf` of `Block PPHJ` (10010; the QCD plugin's light flavours), rounded, if
    /// present.
    pub nf: Option<u8>,
    /// `n_loops_EW` of `Block GGHEW` (22011), if present.
    pub n_loops_ew: Option<f64>,
    /// `eps_order_HEFT` of `Block GGHHEFT` (19999), if present.
    pub eps_order_heft: Option<f64>,
    /// Inputs that were not found and kept their base values.
    pub missing: Vec<&'static str>,
}

/// Read a MadGraph `param_card.dat` (text), starting from `base` for inputs the card does
/// not set. Numbers are kept as the decimals written in the card.
///
/// # Errors
/// [`Error::InvalidInput`] for a number that is not a decimal.
pub fn parse_param_card(text: &str, base: &SmInputs) -> Result<ParamCard> {
    let mut block = String::new();
    let mut entries: BTreeMap<(String, i64), String> = BTreeMap::new();
    for line in text.lines() {
        let content = line.split('#').next().unwrap_or("").trim();
        if content.is_empty() {
            continue;
        }
        let mut fields = content.split_whitespace();
        let first = fields.next().unwrap_or("");
        if first.eq_ignore_ascii_case("block") {
            block = fields.next().unwrap_or("").to_ascii_uppercase();
            continue;
        }
        if first.eq_ignore_ascii_case("decay") {
            block = "DECAY".into();
            continue;
        }
        if let (Ok(code), Some(value)) = (first.parse::<i64>(), fields.next()) {
            entries.insert((block.clone(), code), value.to_string());
        }
    }
    let mut inputs = base.clone();
    let mut missing = Vec::new();
    let mut set = |block: &str, code: i64, name: &'static str, slot: &mut _| -> Result<()> {
        match entries.get(&(block.to_string(), code)) {
            Some(value) => {
                *slot = decimal(value).map_err(|_| {
                    Error::InvalidInput(format!(
                        "param_card: '{value}' ({name}, Block {block} {code}) is not a number"
                    ))
                })?;
            }
            None => missing.push(name),
        }
        Ok(())
    };
    set("SMINPUTS", 1, "aEWM1", &mut inputs.aewm1)?;
    set("SMINPUTS", 2, "Gf", &mut inputs.gf)?;
    set("SMINPUTS", 3, "aS", &mut inputs.alpha_s)?;
    set("MASS", 6, "MT", &mut inputs.mt)?;
    set("MASS", 23, "MZ", &mut inputs.mz)?;
    set("MASS", 25, "MH", &mut inputs.mh)?;
    set("YUKAWA", 6, "ymt", &mut inputs.ymt)?;
    // The bottom mass and Yukawa mass of the QCD pieces are optional (old electroweak cards
    // carry MB = 4.7, which the electroweak and top-loop amplitudes do not use).
    for (block, code, name, slot) in [
        ("MASS", 5, "MB", &mut inputs.mb),
        ("YUKAWA", 5, "ymb", &mut inputs.ymb),
    ] {
        if let Some(value) = entries.get(&(block.to_string(), code)) {
            *slot = decimal(value).map_err(|_| {
                Error::InvalidInput(format!(
                    "param_card: '{value}' ({name}, Block {block} {code}) is not a number"
                ))
            })?;
        }
    }
    let number = |block: &str, code: i64| -> Result<Option<f64>> {
        entries
            .get(&(block.to_string(), code))
            .map(|value| {
                value.parse::<f64>().map_err(|_| {
                    Error::InvalidInput(format!(
                        "param_card: '{value}' (Block {block} {code}) is not a number"
                    ))
                })
            })
            .transpose()
    };
    let nf = match number("PPHJ", 10010)? {
        Some(value) => {
            let rounded = value.round();
            if !(0.0..=6.0).contains(&rounded) {
                return Err(Error::InvalidInput(format!(
                    "param_card: PPHJ_nf (Block PPHJ 10010) must be 0..6, got {value}"
                )));
            }
            Some(rounded as u8)
        }
        None => None,
    };
    Ok(ParamCard {
        inputs,
        mu_r: number("LOOP", 1)?,
        nf,
        n_loops_ew: number("GGHEW", 22011)?,
        eps_order_heft: number("GGHHEFT", 19999)?,
        missing,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fortran_formats_match_the_old_output() {
        assert_eq!(
            fortran_real(5.8687340870758073e-8),
            "   5.8687340870758073E-008"
        );
        assert_eq!(
            fortran_real(-2.1698252286841051e-5),
            "  -2.1698252286841051E-005"
        );
        assert_eq!(fortran_real(1000.0), "   1000.0000000000000     ");
        assert_eq!(fortran_real(500.0), "   500.00000000000000     ");
        assert_eq!(fortran_e15_7(500.0), "  0.5000000E+03");
        assert_eq!(fortran_e15_7(-196.4304), " -0.1964304E+03");
        assert_eq!(fortran_e15_7(0.0), "  0.0000000E+00");
        assert_eq!(fortran_e15_7(1.078959e-5), "  0.1078959E-04");
        assert_eq!(
            matrix_element_line(1, "QCD=6 GGGHEW=2 GGGHEFT=0", 5.8687340870758073e-8),
            " 1) Matrix element for (QCD=6 GGGHEW=2 GGGHEFT=0) =    5.8687340870758073E-008"
        );
        assert!(
            total_lines(2.1698252286841051e-5, 4).ends_with(
                " Total Matrix element =    2.1698252286841051E-005  GeV^           0\n"
            )
        );
    }

    #[test]
    fn the_check_point_is_madgraphs() {
        let point = check_point(125.09);
        let printed = [
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [507.8238, 109.1886, 437.8703, -196.4304],
            [492.1762, -109.1886, -437.8703, 196.4304],
        ];
        for (p, q) in point.momenta.iter().zip(printed) {
            for (a, b) in p.iter().zip(q) {
                assert!((a - b).abs() <= 5e-5, "{a} vs {b}");
            }
        }
        // The old code passed (p1 + p2)^2 and (p1 - pg)^2, formed from all four
        // components, to its scripts as %.17e.
        let [p1, p2, _, pg] = point.momenta;
        let sum: [f64; 4] = std::array::from_fn(|k| p1[k] + p2[k]);
        let difference: [f64; 4] = std::array::from_fn(|k| p1[k] - pg[k]);
        let s = minkowski_dot(&sum, &sum);
        let t = minkowski_dot(&difference, &difference);
        assert_eq!(format!("{s:.17e}"), "1.00000000000000000e6");
        assert_eq!(format!("{t:.17e}"), "-2.95745822106593405e5");
        let table = momentum_table(&point.momenta);
        assert!(table.contains(
            " 3   0.5078238E+03  0.1091886E+03  0.4378703E+03 -0.1964304E+03  0.1250900E+03"
        ));
        // A Higgs mass at or above sqrt(s), or not finite, is an error, not NaN momenta.
        assert_eq!(try_check_point(125.09).unwrap(), point);
        for mh in [CHECK_SQRT_S, 2000.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(
                matches!(try_check_point(mh), Err(Error::InvalidInput(_))),
                "{mh}"
            );
        }
        let massless = try_check_point(0.0).unwrap();
        assert!(massless.momenta.iter().flatten().all(|x| x.is_finite()));
        let heavy = try_check_point(999.0).unwrap();
        assert!(heavy.momenta.iter().flatten().all(|x| x.is_finite()));
        assert!(table.contains(
            " 4   0.4921762E+03 -0.1091886E+03 -0.4378703E+03  0.1964304E+03  0.1078959E-04"
        ));
    }

    #[test]
    fn split_orders_reproduce_the_old_listings() {
        let (process, constraints) =
            parse_process("generate g g > H g GGGHEFT^2==1 GGGHEW^2==1 QCD^2==6").unwrap();
        assert_eq!(process, Process::GgHg);
        let listing = split_orders(process, &constraints).unwrap();
        let labels: Vec<&str> = listing.entries.iter().map(|e| e.label.as_str()).collect();
        assert_eq!(
            labels,
            [
                "QCD=6 GGGHEW=2 GGGHEFT=0",
                "QCD=6 GGGHEW=1 GGGHEFT=1",
                "QCD=6 GGGHEW=0 GGGHEFT=2"
            ]
        );
        let chosen: Vec<bool> = listing.entries.iter().map(|e| e.chosen).collect();
        assert_eq!(chosen, [false, true, false]);
        assert_eq!(listing.entries[0].pairs, [(2, 2), (2, 3), (3, 3)]);
        let (_, top) = parse_process("g g > H g GGGHQCD^2==2").unwrap();
        let listing = split_orders(Process::GgHg, &top).unwrap();
        assert_eq!(listing.entries.len(), 1);
        assert_eq!(listing.entries[0].label, "GGGHQCD=2");
        assert_eq!(listing.entries[0].pairs, [(1, 1)]);
        let (process, ggh) = parse_process("g g > h GGHEFT^2==1 GGHEW^2==1 QCD^2==6").unwrap();
        assert_eq!(process, Process::GgH);
        let listing = split_orders(process, &ggh).unwrap();
        let chosen: Vec<&SplitOrderEntry> = listing.entries.iter().filter(|e| e.chosen).collect();
        assert_eq!(chosen.len(), 1);
        assert_eq!(chosen[0].label, "QCD=6 GGHEW=1 GGHEFT=1");
        // HEFT tree x EW three loops and HEFT one loop x EW two loops.
        assert_eq!(chosen[0].pairs, [(0, 4), (0, 5), (1, 2), (1, 3)]);
        assert!(parse_process("g g > H g g GGGHEW^2==2").is_err());
        assert!(
            split_orders(Process::GgHg, &parse_order_constraints("QCD^2==4").unwrap()).is_err()
        );
    }

    #[test]
    fn the_old_param_card_truncates_aewm1() {
        let card = "Block SMINPUTS\n    1 1.322319e+02 # aEWM1\n    2 1.166390e-05 # Gf\n    3 1.180000e-01 # aS\nBlock MASS\n    6 1.730000e+02 # MT\n   23 9.118760e+01 # MZ\n   25 1.250900e+02 # MH\nBlock YUKAWA\n    6 1.730000e+02 # ymt\nBlock LOOP\n    1 1.250900e+02 # MU_R\nBlock GGHEW\n  22011 9.900000e+01 # n_loops_EW\nDECAY  25 6.382339e-03\n";
        let parsed = parse_param_card(card, &SmInputs::pp_hj_default()).unwrap();
        let old_card = SmInputs {
            aewm1: decimal("132.2319").unwrap(),
            ..SmInputs::electroweak_reference()
        };
        assert_eq!(parsed.inputs, old_card);
        assert_eq!(parsed.mu_r, Some(125.09));
        assert_eq!(parsed.nf, None);
        // MB = 0, ymb = 0 and the QCD plugin's PPHJ_nf (rounded).
        let qcd = parse_param_card(
            "Block MASS\n 5 0.0 # MB\nBlock YUKAWA\n 5 0 # ymb\nBlock PPHJ\n 10010 5.00000033e+00 # PPHJ_nf\n",
            &SmInputs::pp_hj_default(),
        )
        .unwrap();
        assert!(qcd.inputs.mb.is_zero() && qcd.inputs.ymb.is_zero());
        assert_eq!(qcd.nf, Some(5));
        assert!(parse_param_card("Block PPHJ\n 10010 9\n", &SmInputs::pp_hj_default()).is_err());
        assert_eq!(parsed.n_loops_ew, Some(99.0));
        assert!(parsed.missing.is_empty());
        let partial =
            parse_param_card("Block MASS\n 25 1.3e2\n", &SmInputs::pp_hj_default()).unwrap();
        assert_eq!(partial.inputs.mh, decimal("130").unwrap());
        assert_eq!(partial.missing.len(), 6);
        assert!(parse_param_card("Block MASS\n 25 abc\n", &SmInputs::pp_hj_default()).is_err());
    }
}
