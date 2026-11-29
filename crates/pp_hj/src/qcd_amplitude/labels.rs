//! Labels of the master integrals used by the QCD amplitudes: `MS(family, mass, index,
//! permutation, k)` is the `eps^k` coefficient of master `index` of `family`, with the
//! internal quark of mass `mass`, evaluated at the permutation `permutation` of the
//! invariants.

use std::fmt;

use crate::{Error, Result};

/// The six permutations of the invariants `(s, t)`, `u = pp4 - s - t`. The variant
/// `Ut` means `s -> u, t -> t`: the master is evaluated at `(u, t)` in place of `(s, t)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Perm {
    St,
    Ts,
    Ut,
    Su,
    Tu,
    Us,
}

/// One of the three invariants.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Invariant {
    S,
    T,
    U,
}

impl Perm {
    /// All permutations in the order of their numbers `1..=6`.
    pub const ALL: [Perm; 6] = [Perm::St, Perm::Ts, Perm::Ut, Perm::Su, Perm::Tu, Perm::Us];

    /// The number `1..=6` of the old code's `SwapRelations`.
    pub fn number(self) -> u8 {
        match self {
            Perm::St => 1,
            Perm::Ts => 2,
            Perm::Ut => 3,
            Perm::Su => 4,
            Perm::Tu => 5,
            Perm::Us => 6,
        }
    }

    /// The permutation with number `n` (`1..=6`).
    pub fn from_number(n: u8) -> Result<Perm> {
        Perm::ALL
            .get(usize::from(n).wrapping_sub(1))
            .copied()
            .ok_or_else(|| Error::InvalidInput(format!("permutation number {n} is not 1..=6")))
    }

    /// The two-letter label (`"st"`, `"ts"`, ...).
    pub fn label(self) -> &'static str {
        match self {
            Perm::St => "st",
            Perm::Ts => "ts",
            Perm::Ut => "ut",
            Perm::Su => "su",
            Perm::Tu => "tu",
            Perm::Us => "us",
        }
    }

    /// Parse a two-letter label.
    pub fn parse(text: &str) -> Result<Perm> {
        Perm::ALL
            .into_iter()
            .find(|p| p.label() == text)
            .ok_or_else(|| Error::InvalidInput(format!("unknown permutation label {text:?}")))
    }

    /// What `s` and `t` are replaced by.
    pub fn images(self) -> (Invariant, Invariant) {
        use Invariant::*;
        match self {
            Perm::St => (S, T),
            Perm::Ts => (T, S),
            Perm::Ut => (U, T),
            Perm::Su => (S, U),
            Perm::Tu => (T, U),
            Perm::Us => (U, S),
        }
    }

    /// The permutation with the given images of `s` and `t`.
    pub fn from_images(images: (Invariant, Invariant)) -> Option<Perm> {
        Perm::ALL.into_iter().find(|p| p.images() == images)
    }

    /// The label of the same master at the point with `t` and `u` exchanged:
    /// `MS(.., p, ..)` at `(s, u)` equals `MS(.., p.swap_tu(), ..)` at `(s, t)`.
    pub fn swap_tu(self) -> Perm {
        let swap = |x: Invariant| match x {
            Invariant::T => Invariant::U,
            Invariant::U => Invariant::T,
            Invariant::S => Invariant::S,
        };
        let (a, b) = self.images();
        Perm::from_images((swap(a), swap(b))).expect("a permutation")
    }

    /// The permuted `(s, t)` of the point `(s, t, pp4)`.
    pub fn apply<T: Clone + std::ops::Sub<Output = T>>(self, s: &T, t: &T, pp4: &T) -> (T, T) {
        let value = |x: Invariant| match x {
            Invariant::S => s.clone(),
            Invariant::T => t.clone(),
            Invariant::U => pp4.clone() - s.clone() - t.clone(),
        };
        let (a, b) = self.images();
        (value(a), value(b))
    }
}

impl fmt::Display for Perm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

/// The integral families of the amplitudes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Family {
    /// The one-loop box family (label `O`).
    OneLoop,
    A,
    Bs,
    C,
    D,
    F,
    G,
    /// The two-mass family (products of one-loop masters of both masses).
    He,
}

impl Family {
    pub const TWO_LOOP: [Family; 6] = [
        Family::A,
        Family::Bs,
        Family::C,
        Family::D,
        Family::F,
        Family::G,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Family::OneLoop => "O",
            Family::A => "A",
            Family::Bs => "Bs",
            Family::C => "C",
            Family::D => "D",
            Family::F => "F",
            Family::G => "G",
            Family::He => "He",
        }
    }

    pub fn parse(text: &str) -> Result<Family> {
        Ok(match text {
            "O" | "1L" => Family::OneLoop,
            "A" => Family::A,
            "Bs" => Family::Bs,
            "C" => Family::C,
            "D" => Family::D,
            "F" => Family::F,
            "G" => Family::G,
            "He" => Family::He,
            other => {
                return Err(Error::InvalidInput(format!("unknown integral family {other:?}")));
            }
        })
    }

    /// Number of masters of the family per permutation.
    pub fn size(self) -> u16 {
        match self {
            Family::OneLoop => 9,
            Family::A => 73,
            Family::Bs => 50,
            Family::C => 45,
            Family::D => 17,
            Family::F => 73,
            Family::G => 84,
            Family::He => 12,
        }
    }
}

/// The mass of the internal quark of a master (for `He`, the ordered pair).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum MassLabel {
    Top,
    Bottom,
    /// `He` with the top loop coupling to the Higgs and a bottom bubble.
    TopBottom,
    /// `He` with the bottom loop coupling to the Higgs and a top bubble.
    BottomTop,
}

impl MassLabel {
    pub fn label(self) -> &'static str {
        match self {
            MassLabel::Top => "top",
            MassLabel::Bottom => "bottom",
            MassLabel::TopBottom => "topbottom",
            MassLabel::BottomTop => "bottomtop",
        }
    }

    pub fn parse(text: &str) -> Result<MassLabel> {
        Ok(match text {
            "top" => MassLabel::Top,
            "bottom" => MassLabel::Bottom,
            "topbottom" => MassLabel::TopBottom,
            "bottomtop" => MassLabel::BottomTop,
            other => return Err(Error::InvalidInput(format!("unknown mass label {other:?}"))),
        })
    }
}

/// One master of one family, mass and permutation (all its `eps` orders).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct MasterLabel {
    pub family: Family,
    pub mass: MassLabel,
    pub index: u16,
    pub perm: Perm,
}

impl MasterLabel {
    /// Parse `fam,mass,index,perm` (the arguments of `MS` without the order).
    pub fn parse_arguments(args: &[&str]) -> Result<MasterLabel> {
        if args.len() != 4 {
            return Err(Error::InvalidInput(format!("master label needs 4 fields: {args:?}")));
        }
        let family = Family::parse(args[0])?;
        let index: u16 = args[2]
            .parse()
            .map_err(|_| Error::InvalidInput(format!("bad master index {}", args[2])))?;
        if index == 0 || index > family.size() {
            return Err(Error::InvalidInput(format!(
                "master index {index} out of range for family {}",
                family.label()
            )));
        }
        Ok(MasterLabel {
            family,
            mass: MassLabel::parse(args[1])?,
            index,
            perm: Perm::parse(args[3])?,
        })
    }

    /// The label at the point with `t` and `u` exchanged ([`Perm::swap_tu`]).
    pub fn swap_tu(self) -> MasterLabel {
        MasterLabel {
            perm: self.perm.swap_tu(),
            ..self
        }
    }
}

impl fmt::Display for MasterLabel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{},{},{},{}",
            self.family.label(),
            self.mass.label(),
            self.index,
            self.perm.label()
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn permutations_round_trip_and_swap() {
        for p in Perm::ALL {
            assert_eq!(Perm::from_number(p.number()).unwrap(), p);
            assert_eq!(Perm::parse(p.label()).unwrap(), p);
            assert_eq!(p.swap_tu().swap_tu(), p);
        }
        assert_eq!(Perm::St.swap_tu(), Perm::Su);
        assert_eq!(Perm::Ts.swap_tu(), Perm::Us);
        assert_eq!(Perm::Ut.swap_tu(), Perm::Tu);
        let (a, b) = Perm::Ut.apply(&10i64, &-3, &1);
        assert_eq!((a, b), (-6, -3));
    }

    #[test]
    fn labels_parse() {
        let l = MasterLabel::parse_arguments(&["Bs", "top", "12", "ut"]).unwrap();
        assert_eq!(l.to_string(), "Bs,top,12,ut");
        assert!(MasterLabel::parse_arguments(&["A", "top", "74", "st"]).is_err());
    }
}
