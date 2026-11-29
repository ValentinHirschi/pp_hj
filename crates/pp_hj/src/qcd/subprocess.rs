//! Partonic subprocesses, their crossings onto the four amplitude channels, and the colour
//! and averaging factors.
//!
//! # Momenta and invariants
//!
//! Every subprocess uses pp_hj's MadGraph order `p1 p2 -> H(p3) j(p4)` with
//!
//! ```text
//! s = (p1 + p2)^2,   t = (p1 - p4)^2,   u = (p2 - p4)^2 = mH^2 - s - t ,
//! ```
//!
//! whatever the partons are (all of them are massless), so the [`crate::calculator::Points`]
//! of `g g > H g` serve every subprocess unchanged.
//!
//! # Channels
//!
//! The amplitude of each subprocess is one of four channel amplitudes, evaluated at crossed
//! invariants (the old plugin's `Templates/qqg_coupling_update.f` and the channel ids it
//! sent to its worker):
//!
//! | subprocess       | channel                   | plugin set | `(s_ch, t_ch)` |
//! |------------------|---------------------------|------------|----------------|
//! | `g g > H g`      | [`Channel::GgHg`] (3)     | `gghg`     | `(s, t)`       |
//! | `q q~ > H g`     | [`Channel::QQbarHg`] (0)  | `qqhg1`    | `(s, t)`       |
//! | `q~ q > H g`     | [`Channel::QQbarHg`] (0)  | `qqhg1`    | `(s, u)`       |
//! | `q g > H q`      | [`Channel::QgHq`] (1)     | `qqhg2`    | `(s, t)`       |
//! | `g q > H q`      | [`Channel::QgHq`] (1)     | `qqhg2`    | `(s, u)`       |
//! | `q~ g > H q~`    | [`Channel::QbargHqbar`] (2) | `qqhg3`  | `(s, t)`       |
//! | `g q~ > H q~`    | [`Channel::QbargHqbar`] (2) | `qqhg3`  | `(s, u)`       |
//!
//! `q` is any massless quark: the Higgs couples only to the closed heavy-quark loop, so one
//! amplitude serves every light flavour (the PDFs sum over them).
//!
//! # Quark slots
//!
//! The quark amplitude is `T^a_ij sum_k C_k ubar Gamma_k u eps` with the two structures of
//! [`super::quark_tensor`], built from three all-incoming momenta: slot 1 is the `psi` leg
//! (the incoming quark, or the outgoing antiquark), slot 2 the `psibar` leg (the incoming
//! antiquark, or the outgoing quark) and slot 3 the gluon. With `Sij = (qi + qj)^2`:
//!
//! | subprocess    | slot 1 | slot 2 | slot 3 | `S12` | `S13` | `S23` |
//! |---------------|--------|--------|--------|-------|-------|-------|
//! | `q q~ > H g`  | `p1`   | `p2`   | `-p4`  | `s`   | `t`   | `u`   |
//! | `q~ q > H g`  | `p2`   | `p1`   | `-p4`  | `s`   | `u`   | `t`   |
//! | `q g > H q`   | `p1`   | `-p4`  | `p2`   | `t`   | `s`   | `u`   |
//! | `g q > H q`   | `p2`   | `-p4`  | `p1`   | `u`   | `s`   | `t`   |
//! | `q~ g > H q~` | `-p4`  | `p1`   | `p2`   | `t`   | `u`   | `s`   |
//! | `g q~ > H q~` | `-p4`  | `p2`   | `p1`   | `u`   | `t`   | `s`   |
//!
//! `S12` is the invariant of the quark line; the one-loop amplitude depends on it only. The
//! channel invariants are `(s_ch, t_ch) = (S12, S13)` for `q q~ > H g` and
//! `(S13, S12)` for `q g > H q`; for `q~ g > H q~` the plugin's slots are those of
//! `q g > H q` with slots 1 and 2 exchanged, which is why its form factors are those of
//! `q g > H q` with `FF1` and `FF2` exchanged.

use std::fmt;
use std::str::FromStr;

use crate::{Error, Result};

/// The four channel amplitudes of the old plugin, with its channel ids.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Channel {
    /// `q q~ > H g` (plugin channel 0, amplitude set `qqhg1`).
    QQbarHg,
    /// `q g > H q` (plugin channel 1, `qqhg2`).
    QgHq,
    /// `q~ g > H q~` (plugin channel 2, `qqhg3`).
    QbargHqbar,
    /// `g g > H g` (plugin channel 3, `gghg`).
    GgHg,
}

impl Channel {
    /// The plugin's channel id (`0..=3`).
    pub fn plugin_id(self) -> u8 {
        match self {
            Channel::QQbarHg => 0,
            Channel::QgHq => 1,
            Channel::QbargHqbar => 2,
            Channel::GgHg => 3,
        }
    }

    /// The plugin's amplitude set: `gghg`, `qqhg1`, `qqhg2` or `qqhg3`.
    pub fn plugin_set(self) -> &'static str {
        match self {
            Channel::QQbarHg => "qqhg1",
            Channel::QgHq => "qqhg2",
            Channel::QbargHqbar => "qqhg3",
            Channel::GgHg => "gghg",
        }
    }

    /// Number of form factors: 4 for `g g > H g`, 2 for the quark channels.
    pub fn form_factor_count(self) -> usize {
        if self == Channel::GgHg { 4 } else { 2 }
    }

    /// The plugin's overall factor on its returned form factors ("fudge factor"):
    /// `1/(2 sqrt 2)` for `g g > H g`, `1/sqrt 2` for the quark channels.
    pub fn plugin_fudge_factor(self) -> f64 {
        if self == Channel::GgHg {
            0.5 * std::f64::consts::FRAC_1_SQRT_2
        } else {
            std::f64::consts::FRAC_1_SQRT_2
        }
    }
}

/// A partonic subprocess `p1 p2 > H j` (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Subprocess {
    /// `g g > H g`.
    GgHg,
    /// `q q~ > H g`: quark in beam 1.
    QQbarHg,
    /// `q~ q > H g`: quark in beam 2.
    QbarQHg,
    /// `q g > H q`.
    QgHq,
    /// `g q > H q`.
    GqHq,
    /// `q~ g > H q~`.
    QbargHqbar,
    /// `g q~ > H q~`.
    GqbarHqbar,
}

/// The three slot invariants of a quark subprocess (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SlotInvariants {
    /// `S12`: the invariant of the quark line.
    pub s12: f64,
    /// `S13`: slot 1 and the gluon.
    pub s13: f64,
    /// `S23`: slot 2 and the gluon.
    pub s23: f64,
}

/// The light quark flavours accepted in subprocess strings.
const QUARKS: [&str; 6] = ["q", "d", "u", "s", "c", "b"];

/// The parton names accepted in subprocess strings, normalised: `g`, `q` or `qbar`.
fn parton(token: &str) -> Option<&'static str> {
    let token = token.to_ascii_lowercase();
    if token == "g" {
        return Some("g");
    }
    if let Some(stem) = token.strip_suffix('~') {
        return QUARKS.contains(&stem).then_some("qbar");
    }
    QUARKS.contains(&token.as_str()).then_some("q")
}

impl Subprocess {
    /// Every subprocess, gluon fusion first.
    pub const ALL: [Subprocess; 7] = [
        Subprocess::GgHg,
        Subprocess::QQbarHg,
        Subprocess::QbarQHg,
        Subprocess::QgHq,
        Subprocess::GqHq,
        Subprocess::QbargHqbar,
        Subprocess::GqbarHqbar,
    ];

    /// Parse a MadGraph-style subprocess such as `d g > h d`, `g u~ > h u~` or
    /// `q q~ > h g` (`q` and `d`, `u`, `s`, `c`, `b` all stand for a massless quark; case
    /// is ignored; `H` and `h` are the Higgs). The flavours of the incoming and outgoing
    /// quark must agree. Coupling orders after the particles are ignored here (see
    /// [`crate::calculator::terms`]).
    ///
    /// The `b` quark is accepted as a massless external quark; with five light flavours
    /// the bottom-Yukawa diagrams of an external `b` line, which the plugin did not
    /// include, are absent here too.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for anything else.
    pub fn parse(text: &str) -> Result<Self> {
        let invalid = || {
            Error::InvalidInput(format!(
                "'{text}' is not a supported subprocess: use g g > h g, q q~ > h g, q~ q > h g, \
                 q g > h q, g q > h q, q~ g > h q~ or g q~ > h q~ (q = d, u, s, c, b)"
            ))
        };
        let mut tokens: Vec<&str> = text.split_whitespace().collect();
        if tokens.first().is_some_and(|t| t.eq_ignore_ascii_case("generate")) {
            tokens.remove(0);
        }
        let end = tokens.iter().position(|t| t.contains('=')).unwrap_or(tokens.len());
        let tokens = &tokens[..end];
        let [a, b, arrow, higgs, j] = tokens else {
            return Err(invalid());
        };
        if *arrow != ">" || !higgs.eq_ignore_ascii_case("h") {
            return Err(invalid());
        }
        let flavour = |token: &str| token.trim_end_matches('~').to_ascii_lowercase();
        let quark_tokens: Vec<&str> = [*a, *b, *j]
            .into_iter()
            .filter(|token| !token.eq_ignore_ascii_case("g"))
            .collect();
        if quark_tokens.len() == 2 && flavour(quark_tokens[0]) != flavour(quark_tokens[1]) {
            return Err(Error::InvalidInput(format!(
                "'{text}': the quark flavours must agree (the Higgs couples to the closed \
                 heavy-quark loop only)"
            )));
        }
        let kinds = (
            parton(a).ok_or_else(invalid)?,
            parton(b).ok_or_else(invalid)?,
            parton(j).ok_or_else(invalid)?,
        );
        Ok(match kinds {
            ("g", "g", "g") => Subprocess::GgHg,
            ("q", "qbar", "g") => Subprocess::QQbarHg,
            ("qbar", "q", "g") => Subprocess::QbarQHg,
            ("q", "g", "q") => Subprocess::QgHq,
            ("g", "q", "q") => Subprocess::GqHq,
            ("qbar", "g", "qbar") => Subprocess::QbargHqbar,
            ("g", "qbar", "qbar") => Subprocess::GqbarHqbar,
            _ => return Err(invalid()),
        })
    }

    /// A readable label, e.g. `q g > H q`.
    pub fn label(self) -> &'static str {
        match self {
            Subprocess::GgHg => "g g > H g",
            Subprocess::QQbarHg => "q q~ > H g",
            Subprocess::QbarQHg => "q~ q > H g",
            Subprocess::QgHq => "q g > H q",
            Subprocess::GqHq => "g q > H q",
            Subprocess::QbargHqbar => "q~ g > H q~",
            Subprocess::GqbarHqbar => "g q~ > H q~",
        }
    }

    /// A short identifier: `gg`, `qqbar`, `qbarq`, `qg`, `gq`, `qbarg`, `gqbar`.
    pub fn key(self) -> &'static str {
        match self {
            Subprocess::GgHg => "gg",
            Subprocess::QQbarHg => "qqbar",
            Subprocess::QbarQHg => "qbarq",
            Subprocess::QgHq => "qg",
            Subprocess::GqHq => "gq",
            Subprocess::QbargHqbar => "qbarg",
            Subprocess::GqbarHqbar => "gqbar",
        }
    }

    /// The channel amplitude of the subprocess.
    pub fn channel(self) -> Channel {
        match self {
            Subprocess::GgHg => Channel::GgHg,
            Subprocess::QQbarHg | Subprocess::QbarQHg => Channel::QQbarHg,
            Subprocess::QgHq | Subprocess::GqHq => Channel::QgHq,
            Subprocess::QbargHqbar | Subprocess::GqbarHqbar => Channel::QbargHqbar,
        }
    }

    /// Whether the subprocess has a quark line.
    pub fn has_quarks(self) -> bool {
        self != Subprocess::GgHg
    }

    /// Whether the incoming beams are exchanged relative to the channel amplitude, i.e.
    /// whether the channel's `t_ch` is pp_hj's `u`.
    pub fn beams_swapped(self) -> bool {
        matches!(
            self,
            Subprocess::QbarQHg | Subprocess::GqHq | Subprocess::GqbarHqbar
        )
    }

    /// The colour sum of the squared amplitude: `N (N^2 - 1) = 24` for `g g > H g`,
    /// `C_F N = 4` for the quark channels.
    pub fn colour_factor(self) -> f64 {
        if self.has_quarks() { 4.0 } else { 24.0 }
    }

    /// MadGraph's average over the initial-state spins and colours: 256 (`g g`), 36
    /// (`q q~`) or 96 (`q g`).
    pub fn initial_state_average(self) -> f64 {
        match self {
            Subprocess::GgHg => 256.0,
            Subprocess::QQbarHg | Subprocess::QbarQHg => 36.0,
            _ => 96.0,
        }
    }

    /// The channel invariants `(s_ch, t_ch)` of the plugin at the point `(s, t, u)`.
    pub fn channel_invariants(self, s: f64, t: f64, u: f64) -> (f64, f64) {
        if self.beams_swapped() { (s, u) } else { (s, t) }
    }

    /// The slot invariants of a quark subprocess at `(s, t, u)`, or `None` for
    /// `g g > H g` (module documentation).
    pub fn slot_invariants(self, s: f64, t: f64, u: f64) -> Option<SlotInvariants> {
        let (s12, s13, s23) = match self {
            Subprocess::GgHg => return None,
            Subprocess::QQbarHg => (s, t, u),
            Subprocess::QbarQHg => (s, u, t),
            Subprocess::QgHq => (t, s, u),
            Subprocess::GqHq => (u, s, t),
            Subprocess::QbargHqbar => (t, u, s),
            Subprocess::GqbarHqbar => (u, t, s),
        };
        Some(SlotInvariants { s12, s13, s23 })
    }

    /// The all-incoming slot momenta of a quark subprocess from the MadGraph momenta
    /// `[p1, p2, pH, p4]`: `(q1, q2, q3)` = (`psi` leg, `psibar` leg, gluon), or `None`
    /// for `g g > H g` (module documentation).
    pub fn slot_momenta(self, momenta: &[[f64; 4]; 4]) -> Option<[[f64; 4]; 3]> {
        let [p1, p2, _, p4] = *momenta;
        let minus = |p: [f64; 4]| p.map(|x| -x);
        Some(match self {
            Subprocess::GgHg => return None,
            Subprocess::QQbarHg => [p1, p2, minus(p4)],
            Subprocess::QbarQHg => [p2, p1, minus(p4)],
            Subprocess::QgHq => [p1, minus(p4), p2],
            Subprocess::GqHq => [p2, minus(p4), p1],
            Subprocess::QbargHqbar => [minus(p4), p1, p2],
            Subprocess::GqbarHqbar => [minus(p4), p2, p1],
        })
    }
}

impl fmt::Display for Subprocess {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

impl FromStr for Subprocess {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self> {
        Self::parse(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subprocess_strings_are_parsed() {
        let cases = [
            ("g g > h g", Subprocess::GgHg),
            ("G G > H G GGHG1LQCD^2==2", Subprocess::GgHg),
            ("d d~ > h g", Subprocess::QQbarHg),
            ("u~ u > H g", Subprocess::QbarQHg),
            ("d g > h d", Subprocess::QgHq),
            ("generate g d > h d QQHG2LQCD^2==1", Subprocess::GqHq),
            ("s~ g > h s~", Subprocess::QbargHqbar),
            ("g c~ > h c~", Subprocess::GqbarHqbar),
            ("q q~ > h g", Subprocess::QQbarHg),
        ];
        for (text, expected) in cases {
            assert_eq!(Subprocess::parse(text).unwrap(), expected, "{text}");
            assert_eq!(Subprocess::parse(expected.label()).unwrap(), expected);
        }
        for bad in ["d u~ > h g", "d g > h u", "g g > h", "d d > h g", "g g > z g", "t g > h t"] {
            assert!(Subprocess::parse(bad).is_err(), "{bad} was accepted");
        }
    }

    #[test]
    fn slot_invariants_follow_from_the_slot_momenta() {
        // The validation point of the old plugin's pphj_validation_results.txt.
        let momenta = [
            [500.0, 0.0, 0.0, 500.0],
            [500.0, 0.0, 0.0, -500.0],
            [5.0781249999999989e2, 1.0919109249939791e2, 4.3788030840236956e2, -1.9643491540070883e2],
            [4.9218750000000011e2, -1.0919109249939793e2, -4.3788030840236962e2, 1.9643491540070877e2],
        ];
        let dot = |a: &[f64; 4], b: &[f64; 4]| a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
        let sum = |a: &[f64; 4], b: &[f64; 4]| std::array::from_fn::<f64, 4, _>(|i| a[i] + b[i]);
        let [p1, p2, _, p4] = momenta;
        let diff = |a: &[f64; 4], b: &[f64; 4]| std::array::from_fn::<f64, 4, _>(|i| a[i] - b[i]);
        let (s, t, u) = (
            dot(&sum(&p1, &p2), &sum(&p1, &p2)),
            dot(&diff(&p1, &p4), &diff(&p1, &p4)),
            dot(&diff(&p2, &p4), &diff(&p2, &p4)),
        );
        for subprocess in &Subprocess::ALL[1..] {
            let [q1, q2, q3] = subprocess.slot_momenta(&momenta).unwrap();
            let k = subprocess.slot_invariants(s, t, u).unwrap();
            let sq = |a: &[f64; 4], b: &[f64; 4]| dot(&sum(a, b), &sum(a, b));
            for (got, want) in [(sq(&q1, &q2), k.s12), (sq(&q1, &q3), k.s13), (sq(&q2, &q3), k.s23)] {
                assert!((got - want).abs() <= 1e-9 * s, "{subprocess}: {got} vs {want}");
            }
            // The channel invariants are (S12, S13) for q q~ and (S13, S12) otherwise.
            let (s_ch, t_ch) = subprocess.channel_invariants(s, t, u);
            match subprocess.channel() {
                Channel::QQbarHg => assert_eq!((s_ch, t_ch), (k.s12, k.s13)),
                Channel::QgHq => assert_eq!((s_ch, t_ch), (k.s13, k.s12)),
                Channel::QbargHqbar => assert_eq!((s_ch, t_ch), (k.s23, k.s12)),
                Channel::GgHg => unreachable!(),
            }
        }
    }
}
