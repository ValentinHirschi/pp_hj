//! Value types and conventions shared by every module.
//!
//! # Conventions
//!
//! The process is `g(p1) g(p2) -> H(p3) g(p4)` with physical momenta (incoming `p1`, `p2`,
//! outgoing `p3`, `p4`), metric `(+,-,-,-)`, energies and masses in GeV. The invariants are
//!
//! ```text
//! s = (p1 + p2)^2,   t = (p1 - p4)^2,   u = (p2 - p4)^2 = mh2 - s - t .
//! ```
//!
//! Every contribution to the amplitude has the colour structure `f^{abc}` and is decomposed
//! on the four transverse tensor structures `T1..T4` of the old `higgsew` MadGraph plugin
//! (`gggHTensStruc1..4`). A [`FormFactors`] value holds the four coefficients in the
//! normalisation in which the old plugin's form-factor providers returned them, i.e. before
//! multiplication by the coupling prefactor of the contribution:
//!
//! * [`Contribution::Heft`]: `F1 = -4/t`, `F2 = 4/s`, `F3 = -4/s`,
//!   `F4 = -4 (s^2 + s t + t^2 - mh2 (s + t)) / (s t (s + t - mh2))`;
//! * [`Contribution::TopLoop`]: the output of the old `exphj1l.wls`, which includes
//!   `i/(16 pi^2)` and `mt^-3`;
//! * [`Contribution::EwW`], [`Contribution::EwZ`]: the output of the old `expew.wls`, which
//!   includes `-1/(4 pi)^4` and `mV^-4`;
//! * the QCD pieces ([`Contribution::is_qcd`]): see [`crate::qcd`] (the bottom loop is the
//!   top loop's normalisation with `mt -> mb`).

use symbolica::domains::float::{Complex, FloatLike};

/// Mandelstam invariants of `g g -> H g` in GeV^2; `u` is `mh2 - s - t`.
#[derive(Clone, Debug, PartialEq)]
pub struct Invariants<T> {
    /// `(p1 + p2)^2`.
    pub s: T,
    /// `(p1 - p4)^2`, with `p4` the outgoing gluon.
    pub t: T,
    /// Squared Higgs mass.
    pub mh2: T,
}

/// Coefficients of the tensor structures `T1..T4` for one contribution (see the module
/// documentation for the normalisation).
#[derive(Clone, Debug, PartialEq)]
pub struct FormFactors<T: FloatLike> {
    /// `F1..F4`.
    pub values: [Complex<T>; 4],
}

/// The amplitude-level contributions that can be squared or interfered.
///
/// The first four are the `g g -> H g` amplitudes of the original scope; the others are the
/// pure-QCD pieces with exact top- and bottom-mass dependence of the `linlo_pp_hj` plugin
/// (arXiv:2206.10490), which also exist for the quark channels ([`crate::qcd`]). The names of
/// the two-loop pieces follow the plugin's switches: `yt`/`yb` names the quark the Higgs
/// couples to, `mt`/`mb` an additional closed top or bottom loop, `qcd` everything else.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub enum Contribution {
    /// Infinite-top-mass effective theory at tree level (old coupling order `GGGHEFT`).
    Heft,
    /// One-loop QCD with the exact top-mass dependence (old coupling order `GGGHQCD`; the
    /// plugin's one-loop switch `yt`).
    TopLoop,
    /// Two-loop mixed QCD-electroweak amplitude with W bosons and massless quarks
    /// (old coupling orders `GGGHEW` and `WW`).
    EwW,
    /// Two-loop mixed QCD-electroweak amplitude with Z bosons and massless quarks
    /// (old coupling orders `GGGHEW` and `ZZ`).
    EwZ,
    /// One-loop QCD with the Higgs coupled to a bottom loop of exact mass (switch `yb`).
    BottomLoop,
    /// Two-loop QCD, Higgs coupled to the top, no further closed heavy-quark loop (`ytqcd`).
    TopTwoLoopQcd,
    /// Two-loop QCD, Higgs coupled to the top, with a closed top loop (`ytmt`).
    TopTwoLoopTopBubble,
    /// Two-loop QCD, Higgs coupled to the top, with a closed bottom loop (`ytmb`).
    TopTwoLoopBottomBubble,
    /// Two-loop QCD, Higgs coupled to the bottom, no further closed heavy-quark loop (`ybqcd`).
    BottomTwoLoopQcd,
    /// Two-loop QCD, Higgs coupled to the bottom, with a closed bottom loop (`ybmb`).
    BottomTwoLoopBottomBubble,
    /// Two-loop QCD, Higgs coupled to the bottom, with a closed top loop (`ybmt`).
    BottomTwoLoopTopBubble,
}

/// The quark whose Yukawa coupling a QCD contribution carries.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HeavyQuark {
    /// The top quark (`yt`, mass `MT`).
    Top,
    /// The bottom quark (`yb`, mass `MB`).
    Bottom,
}

impl Contribution {
    /// Every contribution, in declaration order.
    pub const ALL: [Contribution; 11] = [
        Contribution::Heft,
        Contribution::TopLoop,
        Contribution::EwW,
        Contribution::EwZ,
        Contribution::BottomLoop,
        Contribution::TopTwoLoopQcd,
        Contribution::TopTwoLoopTopBubble,
        Contribution::TopTwoLoopBottomBubble,
        Contribution::BottomTwoLoopQcd,
        Contribution::BottomTwoLoopBottomBubble,
        Contribution::BottomTwoLoopTopBubble,
    ];

    /// The pure-QCD pieces of the plugin: the two one-loop and the six two-loop ones.
    pub const QCD: [Contribution; 8] = [
        Contribution::TopLoop,
        Contribution::BottomLoop,
        Contribution::TopTwoLoopQcd,
        Contribution::TopTwoLoopTopBubble,
        Contribution::TopTwoLoopBottomBubble,
        Contribution::BottomTwoLoopQcd,
        Contribution::BottomTwoLoopBottomBubble,
        Contribution::BottomTwoLoopTopBubble,
    ];

    /// The six two-loop QCD pieces.
    pub const QCD_TWO_LOOP: [Contribution; 6] = [
        Contribution::TopTwoLoopQcd,
        Contribution::TopTwoLoopTopBubble,
        Contribution::TopTwoLoopBottomBubble,
        Contribution::BottomTwoLoopQcd,
        Contribution::BottomTwoLoopBottomBubble,
        Contribution::BottomTwoLoopTopBubble,
    ];

    /// Whether this is one of the pure-QCD pieces ([`Self::QCD`]).
    pub fn is_qcd(self) -> bool {
        Self::QCD.contains(&self)
    }

    /// Whether this is one of the six two-loop QCD pieces.
    pub fn is_qcd_two_loop(self) -> bool {
        Self::QCD_TWO_LOOP.contains(&self)
    }

    /// The number of loops of the amplitude in QCD counting: 2 for the electroweak and the
    /// two-loop QCD pieces, 1 for the one-loop pieces, 0 for HEFT.
    pub fn loops(self) -> u32 {
        match self {
            Contribution::Heft => 0,
            Contribution::TopLoop | Contribution::BottomLoop => 1,
            _ => 2,
        }
    }

    /// The power of the strong coupling of the coupling prefactor, in units of `1/2`:
    /// 3 (`aS^(3/2)`) for HEFT, the one-loop and the electroweak amplitudes, 5 for the
    /// two-loop QCD pieces.
    pub fn alpha_s_power_halves(self) -> u32 {
        if self.is_qcd_two_loop() { 5 } else { 3 }
    }

    /// The quark whose Yukawa coupling a QCD contribution carries, or `None` for HEFT and
    /// the electroweak contributions.
    pub fn yukawa(self) -> Option<HeavyQuark> {
        match self {
            Contribution::TopLoop
            | Contribution::TopTwoLoopQcd
            | Contribution::TopTwoLoopTopBubble
            | Contribution::TopTwoLoopBottomBubble => Some(HeavyQuark::Top),
            Contribution::BottomLoop
            | Contribution::BottomTwoLoopQcd
            | Contribution::BottomTwoLoopBottomBubble
            | Contribution::BottomTwoLoopTopBubble => Some(HeavyQuark::Bottom),
            Contribution::Heft | Contribution::EwW | Contribution::EwZ => None,
        }
    }

    /// Whether the contribution has a massive bottom quark in a loop: the bottom loop and
    /// the two-loop pieces `ytmb`, `ybqcd`, `ybmb`, `ybmt`.
    pub fn has_massive_bottom(self) -> bool {
        matches!(
            self,
            Contribution::BottomLoop
                | Contribution::TopTwoLoopBottomBubble
                | Contribution::BottomTwoLoopQcd
                | Contribution::BottomTwoLoopBottomBubble
                | Contribution::BottomTwoLoopTopBubble
        )
    }

    /// The plugin's name of a QCD piece (`yt`, `yb`, `ytqcd`, ...), or `None` for the
    /// other contributions.
    pub fn plugin_switch(self) -> Option<&'static str> {
        Some(match self {
            Contribution::TopLoop => "yt",
            Contribution::BottomLoop => "yb",
            Contribution::TopTwoLoopQcd => "ytqcd",
            Contribution::TopTwoLoopTopBubble => "ytmt",
            Contribution::TopTwoLoopBottomBubble => "ytmb",
            Contribution::BottomTwoLoopQcd => "ybqcd",
            Contribution::BottomTwoLoopBottomBubble => "ybmb",
            Contribution::BottomTwoLoopTopBubble => "ybmt",
            Contribution::Heft | Contribution::EwW | Contribution::EwZ => return None,
        })
    }
}
