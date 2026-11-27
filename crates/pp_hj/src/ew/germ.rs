//! Physical root sheets and kinematic chambers of the two canonical systems.
//!
//! # Root sheets
//!
//! The canonical systems register square roots of polynomials in the coordinates
//! `(s, t, b)` (2 roots for the planar family, 8 for the non-planar one). RustFlow
//! identifies the branch of each root at a point by a discrete flag, the *root germ*:
//! the root is either the principal square root of its radicand (for a negative real
//! radicand `R` that is `+i sqrt(|R|)`) or the opposite one.
//!
//! The physical (`+i0`) convention of the amplitude is the one RustFlow's form-factor
//! projector enforces on every boundary it is given: a root is on the opposite sheet
//! exactly when its radicand has the form `threshold - variable` and the variable exceeds
//! the threshold, with thresholds `{0, 1}` for `s` and `t` and `{0, 1, 4}` for `b` and
//! `u = b - s - t`; every other root is principal. For the roots of the two families this
//! reduces to the table [`THRESHOLD_ROOTS`], which the tests of this module derive again
//! from the radicands RustFlow loads.
//!
//! # Chambers
//!
//! RustFlow transports along the straight segment between a stored point and the target
//! and refuses a segment that meets a singular surface. Inside the physical region of
//! `g g -> H g` and its crossings the surfaces that separate usable sources from targets
//! are the coordinate planes `s = 0`, `t = 0`, `u = 0`, `b = 0`, `b = 4` and, for the
//! non-planar family only, the branch surface `4 - b + s = 0` of its sixth root (reached
//! when the crossed invariant `t` or `u` equals `(mH^2 - 4 mV^2)`). [`Chamber`] records
//! the signs that label a cell; two points of the same family can be joined by a
//! straight transport only if their chambers are equal.

use std::fmt;

use symbolica::domains::rational::Rational;
use symbolica_amflow::gg_hg::{HiggsJetIntegralSystem, PluginFamilyKind};
use symbolica_amflow::transport_cache::{RootGerm, RootSheet};

use super::Family;
use crate::{Error, Result};

/// A coordinate of the canonical systems, or the dependent invariant `u = b - s - t`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Variable {
    /// First coordinate.
    S,
    /// Second coordinate.
    T,
    /// Third coordinate, `mH^2 / mV^2`.
    B,
    /// `b - s - t`.
    U,
}

impl Variable {
    /// Thresholds of the physical root-sheet rule for this variable.
    pub fn thresholds(self) -> &'static [i64] {
        match self {
            Variable::S | Variable::T => &[0, 1],
            Variable::B | Variable::U => &[0, 1, 4],
        }
    }

    /// Value of the variable at `point = (s, t, b)`.
    pub fn value(self, point: &[Rational; 3]) -> Rational {
        match self {
            Variable::S => point[0].clone(),
            Variable::T => point[1].clone(),
            Variable::B => point[2].clone(),
            Variable::U => &(&point[2] - &point[0]) - &point[1],
        }
    }
}

/// For each family, the roots whose radicand is `threshold - variable`, as
/// `(zero-based root index, variable, threshold)`. All other roots are always principal.
///
/// Planar: `root1^2 = 4 - b`, `root2^2 = -b`. Non-planar: the same two, then
/// `root3^2 = -b + s + t = -u` and `root7^2 = -t`.
pub const THRESHOLD_ROOTS: [&[(usize, Variable, i64)]; 2] = [
    &[(0, Variable::B, 4), (1, Variable::B, 0)],
    &[
        (0, Variable::B, 4),
        (1, Variable::B, 0),
        (2, Variable::U, 0),
        (6, Variable::T, 0),
    ],
];

fn family_index(family: Family) -> usize {
    match family {
        Family::Planar => 0,
        Family::Nonplanar => 1,
    }
}

/// The RustFlow identifier of a family.
pub fn plugin_kind(family: Family) -> PluginFamilyKind {
    match family {
        Family::Planar => PluginFamilyKind::Planar,
        Family::Nonplanar => PluginFamilyKind::Nonplanar,
    }
}

/// The family a RustFlow system belongs to.
pub fn family_of(system: &HiggsJetIntegralSystem) -> Family {
    match system.basis_map().kind {
        PluginFamilyKind::Planar => Family::Planar,
        PluginFamilyKind::Nonplanar => Family::Nonplanar,
    }
}

/// Exact values of the radicands of all registered roots of `family` at
/// `point = (s, t, b)`, in the canonical root order (`root1`, `root2`, ...).
pub fn radicands(family: Family, point: &[Rational; 3]) -> Vec<Rational> {
    let [s, t, b] = point;
    let n = |value: i64| Rational::from(value);
    let four_minus_b = &n(4) - b;
    let minus_b = &n(0) - b;
    match family {
        Family::Planar => vec![four_minus_b, minus_b],
        Family::Nonplanar => {
            let b2 = b * b;
            let st = s * t;
            // root4^2 = 4 b^2 - b^3 - 4 b s + b^2 s - 4 b t + b^2 t + 4 s t
            //         = b (4 - b) (b - s - t) + 4 s t
            let root4 = &(&(b * &four_minus_b) * &(&(b - s) - t)) + &(&n(4) * &st);
            // root8^2 = 4 b s - 4 s^2 + 4 b t - b^2 t - 4 s t
            let root8 = &(&(&(&(&n(4) * &(b * s)) - &(&n(4) * &(s * s))) + &(&n(4) * &(b * t)))
                - &(&b2 * t))
                - &(&n(4) * &st);
            vec![
                four_minus_b.clone(),
                minus_b,
                &(s + t) - b,
                root4,
                s - b,
                &four_minus_b + s,
                &n(0) - t,
                root8,
            ]
        }
    }
}

/// The physical root sheets of `family` at `point = (s, t, b)`: entry `k` is `true` when
/// root `k + 1` is on the sheet opposite to the principal square root (the convention of
/// [`BoundaryRecord::root_sheets`](super::BoundaryRecord::root_sheets)).
///
/// # Errors
/// [`Error::Kinematics`] when a radicand vanishes at the point, where no sheet is defined.
pub fn physical_root_sheets(family: Family, point: &[Rational; 3]) -> Result<Vec<bool>> {
    let values = radicands(family, point);
    if let Some(index) = values.iter().position(Rational::is_zero) {
        return Err(Error::Kinematics(format!(
            "the point (s, t, b) = ({}, {}, {}) lies on the branch surface of root{} of the {family:?} family",
            point[0],
            point[1],
            point[2],
            index + 1
        )));
    }
    let mut sheets = vec![false; family.roots()];
    for &(root, variable, threshold) in THRESHOLD_ROOTS[family_index(family)] {
        if variable.value(point) > threshold {
            sheets[root] = true;
        }
    }
    Ok(sheets)
}

/// Convert root sheets in canonical root order into RustFlow's [`RootGerm`] for `system`.
///
/// # Errors
/// [`Error::InvalidInput`] when the number of sheets differs from the number of roots.
pub fn root_germ(system: &HiggsJetIntegralSystem, root_sheets: &[bool]) -> Result<RootGerm> {
    let roots = &system.basis_map().roots;
    if roots.len() != root_sheets.len() {
        return Err(Error::InvalidInput(format!(
            "{} root sheets supplied for a system with {} roots",
            root_sheets.len(),
            roots.len()
        )));
    }
    Ok(RootGerm {
        sheets: roots
            .iter()
            .zip(root_sheets)
            .map(|(root, &opposite)| {
                (
                    root.symbol,
                    if opposite {
                        RootSheet::Opposite
                    } else {
                        RootSheet::Principal
                    },
                )
            })
            .collect(),
    })
}

/// Convert a RustFlow [`RootGerm`] of `system` into root sheets in canonical root order.
///
/// # Errors
/// [`Error::InvalidInput`] when the germ does not cover exactly the roots of the system.
pub fn root_sheets(system: &HiggsJetIntegralSystem, germ: &RootGerm) -> Result<Vec<bool>> {
    let roots = &system.basis_map().roots;
    if germ.sheets.len() != roots.len() {
        return Err(Error::InvalidInput(
            "root germ does not match the roots of the system".into(),
        ));
    }
    roots
        .iter()
        .map(|root| match germ.sheets.get(&root.symbol) {
            Some(RootSheet::Principal) => Ok(false),
            Some(RootSheet::Opposite) => Ok(true),
            None => Err(Error::InvalidInput(
                "root germ does not match the roots of the system".into(),
            )),
        })
        .collect()
}

/// The physical root germ of `system` at `point = (s, t, b)`, ready for RustFlow.
///
/// # Errors
/// As [`physical_root_sheets`].
pub fn physical_root_germ(
    system: &HiggsJetIntegralSystem,
    point: &[Rational; 3],
) -> Result<RootGerm> {
    root_germ(system, &physical_root_sheets(family_of(system), point)?)
}

/// Sign of a non-zero real quantity.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Sign {
    /// Strictly negative.
    Negative,
    /// Strictly positive.
    Positive,
}

impl Sign {
    /// Sign of `value`, or `None` when it is zero.
    pub fn of(value: &Rational) -> Option<Self> {
        if value.is_zero() {
            None
        } else if value.is_negative() {
            Some(Sign::Negative)
        } else {
            Some(Sign::Positive)
        }
    }

    fn symbol(self) -> char {
        match self {
            Sign::Negative => '-',
            Sign::Positive => '+',
        }
    }
}

/// The cell of the kinematic space a point of one family lies in.
///
/// Two points can be connected by a straight RustFlow transport only if their chambers
/// are equal. [`Chamber::invariant_signs`] is the coarser label used by
/// [`BoundarySource::nearest`](super::BoundarySource::nearest).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Chamber {
    /// Family the point belongs to.
    pub family: Family,
    /// Sign of `s`.
    pub s: Sign,
    /// Sign of `t`.
    pub t: Sign,
    /// Sign of `u = b - s - t`.
    pub u: Sign,
    /// Sign of `b`.
    pub b: Sign,
    /// Sign of `4 - b`.
    pub four_minus_b: Sign,
    /// Non-planar family only: sign of `4 - b + s`, the radicand of its sixth root.
    /// `None` for the planar family, whose alphabet does not contain this surface.
    pub root6: Option<Sign>,
}

impl Chamber {
    /// Classify `point = (s, t, b)`.
    ///
    /// # Errors
    /// [`Error::Kinematics`] when the point lies on one of the surfaces that separate
    /// chambers.
    pub fn of(family: Family, point: &[Rational; 3]) -> Result<Self> {
        let [s, t, b] = point;
        let four = Rational::from(4);
        let sign = |name: &str, value: Rational| {
            Sign::of(&value).ok_or_else(|| {
                Error::Kinematics(format!(
                    "the point (s, t, b) = ({s}, {t}, {b}) lies on the singular surface {name} = 0"
                ))
            })
        };
        Ok(Self {
            family,
            s: sign("s", s.clone())?,
            t: sign("t", t.clone())?,
            u: sign("u = b - s - t", Variable::U.value(point))?,
            b: sign("b", b.clone())?,
            four_minus_b: sign("4 - b", &four - b)?,
            root6: match family {
                Family::Planar => None,
                Family::Nonplanar => Some(sign("4 - b + s", &(&four - b) + s)?),
            },
        })
    }

    /// Signs of `s`, `t`, `u`, `b` and `4 - b`: the chamber label of
    /// [`BoundarySource::nearest`](super::BoundarySource::nearest), which does not
    /// distinguish the two sides of the non-planar surface `4 - b + s = 0`.
    pub fn invariant_signs(&self) -> [Sign; 5] {
        [self.s, self.t, self.u, self.b, self.four_minus_b]
    }
}

impl fmt::Display for Chamber {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{:?}[s{} t{} u{} b{} (4-b){}",
            self.family,
            self.s.symbol(),
            self.t.symbol(),
            self.u.symbol(),
            self.b.symbol(),
            self.four_minus_b.symbol()
        )?;
        if let Some(sign) = self.root6 {
            write!(f, " (4-b+s){}", sign.symbol())?;
        }
        write!(f, "]")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;
    use symbolica::atom::{Atom, AtomCore, AtomView};
    use symbolica::coefficient::Coefficient;

    fn rational(numerator: i64, denominator: i64) -> Rational {
        Rational::from((numerator, denominator))
    }

    fn exact(atom: &Atom) -> Rational {
        let reduced = atom.together().cancel();
        if let AtomView::Num(number) = reduced.as_view()
            && let Coefficient::Complex(value) = number.get_coeff_view().to_owned()
            && value.im.is_zero()
        {
            return value.re;
        }
        panic!("not an exact real rational: {atom}");
    }

    /// The hard-coded radicands and the threshold table agree with the systems RustFlow
    /// loads, with the rule stated exactly as in RustFlow's projector.
    #[test]
    fn table_matches_rustflow_roots() {
        crate::data::install();
        let points = [
            [rational(156, 1), rational(-86, 1), rational(13074, 5399)],
            [rational(-7, 3), rational(11, 5), rational(14631, 7775)],
            [rational(1, 7), rational(-3, 11), rational(9, 2)],
            [rational(-67, 1), rational(-86, 1), rational(1, 3)],
        ];
        for family in [Family::Planar, Family::Nonplanar] {
            let system = HiggsJetIntegralSystem::load(plugin_kind(family), "pp_hj").unwrap();
            assert_eq!(family_of(&system), family);
            let map = system.basis_map();
            assert_eq!(map.roots.len(), family.roots());
            let [s, t, b] = map.coordinates.map(Atom::var);
            let variables = [
                (Variable::S, s.clone()),
                (Variable::T, t.clone()),
                (Variable::B, b.clone()),
                (Variable::U, &b - &s - &t),
            ];
            let mut table = Vec::new();
            for (index, root) in map.roots.iter().enumerate() {
                for (variable, expression) in &variables {
                    for &threshold in variable.thresholds() {
                        if (&root.radicand - (Atom::num(threshold) - expression))
                            .expand()
                            .is_zero()
                        {
                            table.push((index, *variable, threshold));
                        }
                    }
                }
            }
            assert_eq!(table, THRESHOLD_ROOTS[family_index(family)]);
            for point in &points {
                let values = radicands(family, point);
                for (root, value) in map.roots.iter().zip(&values) {
                    let rules: BTreeMap<Atom, Atom> = map
                        .coordinates
                        .iter()
                        .zip(point)
                        .map(|(&symbol, value)| (Atom::var(symbol), Atom::num(value.clone())))
                        .collect();
                    let mut radicand = root.radicand.clone();
                    for (variable, value) in &rules {
                        radicand = radicand.replace(variable.clone()).with(value.clone());
                    }
                    assert_eq!(&exact(&radicand.expand()), value, "{family:?} {point:?}");
                }
                let sheets = physical_root_sheets(family, point).unwrap();
                let germ = root_germ(&system, &sheets).unwrap();
                assert_eq!(root_sheets(&system, &germ).unwrap(), sheets);
                assert_eq!(physical_root_germ(&system, point).unwrap(), germ);
            }
            assert!(root_germ(&system, &[true]).is_err());
        }
    }

    #[test]
    fn sheets_of_the_four_crossings() {
        // Physical point of the W seeds: s = 156.08..., t = -86.05..., u = 67.6....
        let s = rational(7971503245, 51071474);
        let t = rational(-2233407629, 25953770);
        let b = rational(13074, 5399);
        let u = &(&b - &s) - &t;
        assert!(u.is_negative());
        let crossings = [
            [s.clone(), u.clone(), b.clone()],
            [s.clone(), t.clone(), b.clone()],
            [u.clone(), t.clone(), b.clone()],
            [t.clone(), s.clone(), b.clone()],
        ];
        for point in &crossings {
            assert_eq!(
                physical_root_sheets(Family::Planar, point).unwrap(),
                [false, true]
            );
        }
        let nonplanar: Vec<_> = crossings
            .iter()
            .map(|point| physical_root_sheets(Family::Nonplanar, point).unwrap())
            .collect();
        let base = [false, true, false, false, false, false, false, false];
        assert_eq!(nonplanar[0], base);
        assert_eq!(nonplanar[1], base);
        // Crossing (u, t, b): the dependent invariant is s > 0, root3 flips.
        assert_eq!(
            nonplanar[2],
            [false, true, true, false, false, false, false, false]
        );
        // Crossing (t, s, b): the second coordinate is s > 0, root7 flips.
        assert_eq!(
            nonplanar[3],
            [false, true, false, false, false, false, true, false]
        );
        // b above 4 flips root1.
        assert_eq!(
            physical_root_sheets(Family::Planar, &[s.clone(), t.clone(), rational(9, 2)]).unwrap(),
            [true, true]
        );
    }

    #[test]
    fn chambers_and_branch_surfaces() {
        let b = rational(13074, 5399);
        let s = rational(156, 1);
        let large = [rational(-67, 1), rational(-86, 1), b.clone()];
        let small = [rational(-1, 1), rational(-152, 1), b.clone()];
        let planar_large = Chamber::of(Family::Planar, &large).unwrap();
        let planar_small = Chamber::of(Family::Planar, &small).unwrap();
        assert_eq!(planar_large, planar_small);
        assert_eq!(planar_large.root6, None);
        let nonplanar_large = Chamber::of(Family::Nonplanar, &large).unwrap();
        let nonplanar_small = Chamber::of(Family::Nonplanar, &small).unwrap();
        assert_ne!(nonplanar_large, nonplanar_small);
        assert_eq!(
            nonplanar_large.invariant_signs(),
            nonplanar_small.invariant_signs()
        );
        assert_eq!(nonplanar_large.root6, Some(Sign::Negative));
        assert_eq!(nonplanar_small.root6, Some(Sign::Positive));
        assert_eq!(
            nonplanar_small.to_string(),
            "Nonplanar[s- t- u+ b+ (4-b)+ (4-b+s)+]"
        );
        let physical = Chamber::of(Family::Planar, &[s.clone(), rational(-86, 1), b.clone()]);
        assert_eq!(physical.unwrap().to_string(), "Planar[s+ t- u- b+ (4-b)+]");
        // On the surface 4 - b + s = 0 neither a chamber nor a root germ exists.
        let surface = [&b - &rational(4, 1), rational(-86, 1), b.clone()];
        assert!(matches!(
            Chamber::of(Family::Nonplanar, &surface),
            Err(Error::Kinematics(_))
        ));
        assert!(matches!(
            physical_root_sheets(Family::Nonplanar, &surface),
            Err(Error::Kinematics(_))
        ));
        assert!(Chamber::of(Family::Planar, &surface).is_ok());
        assert!(matches!(
            Chamber::of(Family::Planar, &[s, rational(0, 1), b]),
            Err(Error::Kinematics(_))
        ));
    }
}
