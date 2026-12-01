//! Steering of the QCD pieces: renormalisation inputs and the output mode.
//!
//! In the spirit of the plugin's parameters (`PPHJ_nf`, `MU_R`, `KmOSReplace`,
//! `KyOSReplace`, the `eps_order` of each vertex), adapted to one options value:
//!
//! | option           | plugin                         | default |
//! |------------------|--------------------------------|---------|
//! | `nf`             | `PPHJ_nf` (`nq`)               | 5 (the validation card) |
//! | `mu_r`           | `MU_R`                         | `MH` |
//! | `mu_m`           | (the plugin used `MU_R`)       | `mu_r` |
//! | `mass_scheme`    | `Kmos` (0 = MSbar, 1 = on-shell) | MSbar |
//! | `yukawa_scheme`  | `Kyos`                         | MSbar |
//! | `bottom_mass_scheme`, `bottom_yukawa_scheme` | (global in the plugin) | as the two above |
//! | `output`         | `UPDATE_LINLO_EPSORD`          | [`QcdOutput::AmplitudeOrders`] `{0, 0}` |
//!
//! The masses and Yukawa couplings are those of the [`crate::params::Parameters`]
//! (`MT`, `ymt`, `MB`, `ymb`, `MH`); the defaults of pp_hj
//! ([`crate::params::SmInputs::pp_hj_default`]) are the masses of the QCD boundary grid.
//! A param_card's `MU_R` and `PPHJ_nf` (`crate::calculator::madgraph::ParamCard`) are the
//! command line's defaults of `mu_r` and `nf`. In the MSbar schemes the
//! masses and Yukawa masses are the running values at `mu_m` (default `mu_r`, as in the
//! plugin; nothing is run). `alpha_s` is given per evaluation, as for every other
//! contribution.
//!
//! # Scale variations and their cost
//!
//! * `mu_r` (the scale of `alpha_s`, and of the masses while `mu_m` follows it) costs
//!   nothing: the two-loop form factors are polynomials in `L = ln(mu_r^2/mH^2)` and the
//!   one-loop ones at `eps^1, eps^2` follow from `(mu^2/m^2)^eps`; a per-point scale is
//!   free as well.
//! * `mu_m`, a separate scale of the MSbar masses and Yukawa couplings: the masses stay the given `m(mu_m)`, so the master integrals are
//!   the same; the two-loop `ytqcd` and `ybqcd` change by the difference of their MSbar and
//!   on-shell counterterms (linear in `ln(mu_m^2/m^2)`), which costs one more evaluation of
//!   their coefficients (no transport) when `mu_m` differs from `mu_r`.
//! * Running the masses with the scale, i.e. `m(mu)` at every `mu` in the propagators,
//!   changes the masses of the master integrals: every new value needs its own transports
//!   (off the grid's masses), as a new mass does. pp_hj does not run masses.

use crate::{Error, Result};

/// Renormalisation scheme of the heavy-quark masses or Yukawa couplings.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Scheme {
    /// MSbar at `mu_r` (the plugin's default, `K = 0`).
    #[default]
    MsBar,
    /// On-shell (`K = 1`).
    OnShell,
}

impl Scheme {
    /// Parse `msbar` or `on-shell` (also `os`, `onshell`; case-insensitive).
    pub fn parse(text: &str) -> Result<Self> {
        match text.trim().to_ascii_lowercase().as_str() {
            "msbar" | "ms-bar" | "ms" => Ok(Scheme::MsBar),
            "os" | "onshell" | "on-shell" | "on_shell" => Ok(Scheme::OnShell),
            other => Err(Error::InvalidInput(format!(
                "unknown scheme '{other}': use msbar or on-shell"
            ))),
        }
    }

    /// `msbar` or `on-shell`.
    pub fn name(self) -> &'static str {
        match self {
            Scheme::MsBar => "msbar",
            Scheme::OnShell => "on-shell",
        }
    }
}

/// What a QCD term evaluates to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum QcdOutput {
    /// The plugin's output: the `eps^one_loop` coefficient of every one-loop and the
    /// `eps^two_loop` coefficient of every two-loop amplitude, renormalised and not
    /// IR-subtracted, combined into the requested squares and interferences. `{0, 0}`
    /// reproduces the old plugin's default (`2Re(A2^(0) conj(A1^(0)))`, ...).
    AmplitudeOrders {
        /// Order of the one-loop amplitudes, `0..=2`.
        one_loop: i8,
        /// Order of the two-loop amplitudes, `-2..=0`.
        two_loop: i8,
    },
    /// The `eps^order` coefficient of each squared term, cross terms included:
    /// `[2Re(A2 conj A1)]_k = sum_j 2Re(A2^(k-j) conj A1^(j))`,
    /// `[|A1|^2]_k = sum_j A1^(j) conj A1^(k-j)`. Defined for `[|A1|^2]_k`, `k = 0..2`
    /// (the one-loop amplitude is known to `eps^2`), `[2Re(A2 conj A1)]_k`, `k = -2..0`, and
    /// `[|A2|^2]_k`, `k <= -2`. Orders below a term's leading power give exact zeros;
    /// orders above its known range are refused. The bilinear form is the
    /// four-dimensional (tHV) one of the tensor structures: a `d`-dimensional (CDR) Gram
    /// matrix would change these coefficients, but not the finite remainder.
    Laurent {
        /// The order in `eps`.
        order: i8,
    },
    /// The IR-subtracted finite remainder at `eps -> 0`: every two-loop amplitude is
    /// replaced by its finite remainder (Catani's operator on the full one-loop amplitude
    /// of the same Yukawa coupling, [`super::ir`]) and every one-loop and HEFT amplitude by
    /// its `eps^0` coefficient, so that `2Re(A2 conj A1)` gives
    /// `2Re(F^(2) conj A1^(0))`. For terms with one-loop and HEFT pieces only it equals
    /// `AmplitudeOrders {0, 0}`; the remainder of `|A2|^2` (and of interferences of two
    /// two-loop pieces) is not defined at this order.
    FiniteRemainder,
}

impl Default for QcdOutput {
    fn default() -> Self {
        QcdOutput::AmplitudeOrders {
            one_loop: 0,
            two_loop: 0,
        }
    }
}

impl QcdOutput {
    /// Parse `orders`, `orders:a,b`, `laurent:k` or `remainder` (`a`, `b`, `k` integers;
    /// `orders` alone is `orders:0,0`).
    pub fn parse(text: &str) -> Result<Self> {
        let lower = text.trim().to_ascii_lowercase();
        let (head, tail) = match lower.split_once(':') {
            Some((head, tail)) => (head.trim().to_string(), Some(tail.trim().to_string())),
            None => (lower.clone(), None),
        };
        let invalid = || {
            Error::InvalidInput(format!(
                "'{text}' is not a QCD output: use orders[:a,b], laurent:k or remainder"
            ))
        };
        let integer = |value: &str| value.trim().parse::<i8>().map_err(|_| invalid());
        let output = match (head.as_str(), tail) {
            ("orders" | "amplitude-orders", None) => QcdOutput::default(),
            ("orders" | "amplitude-orders", Some(tail)) => {
                let (a, b) = tail.split_once(',').ok_or_else(invalid)?;
                QcdOutput::AmplitudeOrders {
                    one_loop: integer(a)?,
                    two_loop: integer(b)?,
                }
            }
            ("laurent", Some(tail)) => QcdOutput::Laurent { order: integer(&tail)? },
            ("remainder" | "finite-remainder", None) => QcdOutput::FiniteRemainder,
            _ => return Err(invalid()),
        };
        output.validate()?;
        Ok(output)
    }

    /// Check the orders.
    pub fn validate(&self) -> Result<()> {
        match *self {
            QcdOutput::AmplitudeOrders { one_loop, two_loop } => {
                if !(0..=2).contains(&one_loop) || !(-2..=0).contains(&two_loop) {
                    return Err(Error::InvalidInput(format!(
                        "the plugin's amplitude orders are eps^0..eps^2 at one loop and \
                         eps^-2..eps^0 at two loops, got ({one_loop}, {two_loop})"
                    )));
                }
            }
            QcdOutput::Laurent { order } => {
                if !(-4..=4).contains(&order) {
                    return Err(Error::InvalidInput(format!(
                        "a Laurent order of a squared QCD term lies in -4..=4, got {order}"
                    )));
                }
            }
            QcdOutput::FiniteRemainder => {}
        }
        Ok(())
    }

    /// A short label: `orders:a,b`, `laurent:k` or `remainder`.
    pub fn label(&self) -> String {
        match self {
            QcdOutput::AmplitudeOrders { one_loop, two_loop } => format!("orders:{one_loop},{two_loop}"),
            QcdOutput::Laurent { order } => format!("laurent:{order}"),
            QcdOutput::FiniteRemainder => "remainder".into(),
        }
    }
}

/// The renormalisation scale of the QCD pieces in one evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RenormalisationScale<'a> {
    /// The scale of the options ([`QcdOptions::mu_r`], default `MH`) at every point.
    Reference,
    /// One scale per point in GeV (the `mu_r` column of an input).
    PerPoint(&'a [f64]),
}

impl RenormalisationScale<'_> {
    /// The scale at point `index`, `reference` for [`Self::Reference`].
    #[inline]
    pub fn value(&self, reference: f64, index: usize) -> f64 {
        match self {
            RenormalisationScale::Reference => reference,
            RenormalisationScale::PerPoint(values) => values[index],
        }
    }

    /// Check one positive, finite value per point.
    ///
    /// # Errors
    /// [`Error::InvalidInput`] otherwise.
    pub fn check(&self, points: usize) -> Result<()> {
        if let RenormalisationScale::PerPoint(values) = self {
            if values.len() != points {
                return Err(Error::InvalidInput(format!(
                    "{} renormalisation scales for {points} points",
                    values.len()
                )));
            }
            if let Some((index, mu)) = values
                .iter()
                .enumerate()
                .find(|(_, mu)| !(**mu > 0.0 && mu.is_finite()))
            {
                return Err(Error::InvalidInput(format!(
                    "the renormalisation scale of point {index} must be positive and finite, got {mu}"
                )));
            }
        }
        Ok(())
    }
}

/// Whether a QCD contribution has a massive top quark in a loop: the Higgs on a top loop
/// (`top`, `ytqcd`, `ytmt`, `ytmb`) or a closed top loop (`ybmt`).
fn has_massive_top(contribution: &crate::Contribution) -> bool {
    use crate::Contribution as C;
    matches!(
        contribution,
        C::TopLoop | C::TopTwoLoopQcd | C::TopTwoLoopTopBubble | C::TopTwoLoopBottomBubble | C::BottomTwoLoopTopBubble
    )
}

/// The options of the QCD pieces (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QcdOptions {
    /// Number of massless quark flavours `n_l` in the strong coupling and the loops
    /// (`PPHJ_nf`): the heavy quarks are decoupled. With a bottom-mass piece and `nf = 5`
    /// (or 6) the bottom quark is counted twice (massless and massive), as in the plugin's
    /// validation card, and with a top-mass piece and `nf = 6` the top quark;
    /// [`crate::calculator::Calculator`] warns about it
    /// ([`QcdOptions::bottom_counted_twice`]).
    pub nf: u8,
    /// Renormalisation scale in GeV; `None` means `MH`. A per-point scale
    /// ([`RenormalisationScale::PerPoint`]) replaces it point by point.
    pub mu_r: Option<f64>,
    /// Scale of the MSbar masses and Yukawa couplings in GeV; `None` means the
    /// renormalisation scale (point by point when that is given per point). Only the
    /// two-loop `ytqcd` and `ybqcd` with an MSbar scheme depend on it (module
    /// documentation).
    pub mu_m: Option<f64>,
    /// Scheme of the heavy-quark masses in the propagators (of the bottom quark too unless
    /// [`Self::bottom_mass_scheme`] is given).
    pub mass_scheme: Scheme,
    /// Scheme of the Yukawa couplings (of the bottom quark too unless
    /// [`Self::bottom_yukawa_scheme`] is given).
    pub yukawa_scheme: Scheme,
    /// Scheme of the bottom mass when it differs from [`Self::mass_scheme`] (e.g. the top
    /// mass on shell and the bottom mass MSbar). The counterterms of a quark's mass enter
    /// the two-loop piece of its own Yukawa coupling only (`ytqcd`, `ybqcd`).
    pub bottom_mass_scheme: Option<Scheme>,
    /// Scheme of the bottom Yukawa coupling when it differs from [`Self::yukawa_scheme`].
    pub bottom_yukawa_scheme: Option<Scheme>,
    /// What a term evaluates to.
    pub output: QcdOutput,
}

impl Default for QcdOptions {
    fn default() -> Self {
        Self {
            nf: 5,
            mu_r: None,
            mu_m: None,
            mass_scheme: Scheme::MsBar,
            yukawa_scheme: Scheme::MsBar,
            bottom_mass_scheme: None,
            bottom_yukawa_scheme: None,
            output: QcdOutput::default(),
        }
    }
}

impl QcdOptions {
    /// Check the values.
    pub fn validate(&self) -> Result<()> {
        if self.nf > 6 {
            return Err(Error::InvalidInput(format!(
                "the number of light flavours must be at most 6, got {}",
                self.nf
            )));
        }
        if let Some(mu) = self.mu_r
            && !(mu > 0.0 && mu.is_finite())
        {
            return Err(Error::InvalidInput(format!(
                "the renormalisation scale must be positive and finite, got {mu}"
            )));
        }
        if let Some(mu) = self.mu_m
            && !(mu > 0.0 && mu.is_finite())
        {
            return Err(Error::InvalidInput(format!(
                "the scale of the masses and Yukawa couplings must be positive and finite, got {mu}"
            )));
        }
        self.output.validate()
    }

    /// The renormalisation scale for a Higgs mass `mh`.
    pub fn mu_r_or(&self, mh: f64) -> f64 {
        self.mu_r.unwrap_or(mh)
    }

    /// The scale of the MSbar masses and Yukawa couplings when the renormalisation scale is
    /// `mu_r`.
    pub fn mu_m_or(&self, mu_r: f64) -> f64 {
        self.mu_m.unwrap_or(mu_r)
    }

    /// The schemes `(mass, Yukawa)` of a heavy quark.
    pub fn schemes(&self, quark: crate::types::HeavyQuark) -> (Scheme, Scheme) {
        match quark {
            crate::types::HeavyQuark::Top => (self.mass_scheme, self.yukawa_scheme),
            crate::types::HeavyQuark::Bottom => (
                self.bottom_mass_scheme.unwrap_or(self.mass_scheme),
                self.bottom_yukawa_scheme.unwrap_or(self.yukawa_scheme),
            ),
        }
    }

    /// Whether the mass or Yukawa scheme of `quark` is MSbar, so that the two-loop
    /// amplitudes of its Yukawa coupling depend on `mu_m`.
    pub fn has_running_masses(&self, quark: crate::types::HeavyQuark) -> bool {
        let (mass, yukawa) = self.schemes(quark);
        mass == Scheme::MsBar || yukawa == Scheme::MsBar
    }

    /// The four schemes by the names of their options, as valid input: `mass_scheme` and
    /// `yukawa_scheme` (the top quark's, the default of the bottom quark's), and
    /// `bottom_mass_scheme` and `bottom_yukawa_scheme` (the bottom quark's in effect).
    pub fn scheme_entries(&self) -> [(&'static str, &'static str); 4] {
        let (bottom_mass, bottom_yukawa) = self.schemes(crate::types::HeavyQuark::Bottom);
        [
            ("mass_scheme", self.mass_scheme.name()),
            ("yukawa_scheme", self.yukawa_scheme.name()),
            ("bottom_mass_scheme", bottom_mass.name()),
            ("bottom_yukawa_scheme", bottom_yukawa.name()),
        ]
    }

    /// A short description of the schemes: `msbar`, `on-shell`, or per quark
    /// (`top ..., bottom ...`), for the mass or the Yukawa coupling (for messages; the
    /// options themselves are [`Self::scheme_entries`]).
    pub fn scheme_label(&self, yukawa: bool) -> String {
        let pick = |quark| {
            let (m, y) = self.schemes(quark);
            if yukawa { y } else { m }
        };
        let (top, bottom) = (pick(crate::types::HeavyQuark::Top), pick(crate::types::HeavyQuark::Bottom));
        if top == bottom {
            top.name().to_string()
        } else {
            format!("top {}, bottom {}", top.name(), bottom.name())
        }
    }

    /// The warning for terms with a heavy quark that is also one of the `nf` massless
    /// flavours (possible double counting): a bottom-mass piece
    /// ([`crate::Contribution::has_massive_bottom`]) at `nf = 5` or `6`, and a top-mass piece
    /// (the Higgs on a top loop, or a closed top loop) at `nf = 6`; `None` otherwise.
    pub fn bottom_counted_twice(
        &self,
        contributions: impl IntoIterator<Item = crate::Contribution>,
    ) -> Option<String> {
        if self.nf < 5 {
            return None;
        }
        let contributions: Vec<crate::Contribution> = contributions.into_iter().collect();
        let pieces = |massive: fn(&crate::Contribution) -> bool| -> Vec<&'static str> {
            let mut list: Vec<&str> = contributions
                .iter()
                .copied()
                .filter(massive)
                .filter_map(|c| {
                    c.plugin_switch().map(|s| match s {
                        "yb" => "bottom",
                        "yt" => "top",
                        other => other,
                    })
                })
                .collect();
            list.sort_unstable();
            list.dedup();
            list
        };
        let flavours = if self.nf == 5 { "five" } else { "six" };
        let mut clauses = Vec::new();
        let bottom = pieces(|c| c.has_massive_bottom());
        if !bottom.is_empty() {
            clauses.push(format!(
                "the bottom-mass piece(s) {} are used with nf = {}: the bottom quark is then both \
                 one of the {flavours} massless flavours and a massive loop (possible double \
                 counting)",
                bottom.join(", "),
                self.nf
            ));
        }
        if self.nf >= 6 {
            let top = pieces(has_massive_top);
            if !top.is_empty() {
                clauses.push(format!(
                    "the top-mass piece(s) {} are used with nf = {}: the top quark is then both \
                     one of the six massless flavours and a massive loop (possible double \
                     counting)",
                    top.join(", "),
                    self.nf
                ));
            }
        }
        (!clauses.is_empty()).then(|| {
            format!(
                "{}; use nf = 4 for a consistent four-flavour treatment",
                clauses.join("; ")
            )
        })
    }

    /// Whether the options are those of the one-loop amplitudes as the generic
    /// `g g > H g` evaluator computes them: the `eps^0` coefficients.
    pub fn one_loop_at_eps0(&self) -> bool {
        match self.output {
            QcdOutput::AmplitudeOrders { one_loop, .. } => one_loop == 0,
            QcdOutput::Laurent { order } => order == 0,
            QcdOutput::FiniteRemainder => true,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn output_modes_are_parsed() {
        assert_eq!(QcdOutput::parse("orders").unwrap(), QcdOutput::default());
        assert_eq!(
            QcdOutput::parse("orders:2,-1").unwrap(),
            QcdOutput::AmplitudeOrders { one_loop: 2, two_loop: -1 }
        );
        assert_eq!(QcdOutput::parse("Laurent:-2").unwrap(), QcdOutput::Laurent { order: -2 });
        assert_eq!(QcdOutput::parse("remainder").unwrap(), QcdOutput::FiniteRemainder);
        for bad in ["orders:3,0", "orders:0,1", "laurent", "laurent:9", "poles", "orders:a,b"] {
            assert!(QcdOutput::parse(bad).is_err(), "{bad}");
        }
        for output in [QcdOutput::default(), QcdOutput::Laurent { order: 1 }, QcdOutput::FiniteRemainder] {
            assert_eq!(QcdOutput::parse(&output.label()).unwrap(), output);
        }
        assert_eq!(Scheme::parse("OS").unwrap(), Scheme::OnShell);
        assert!(Scheme::parse("pole").is_err());
        assert!(QcdOptions { nf: 7, ..QcdOptions::default() }.validate().is_err());
        assert!(QcdOptions { mu_r: Some(-1.0), ..QcdOptions::default() }.validate().is_err());
        assert!(QcdOptions { mu_m: Some(0.0), ..QcdOptions::default() }.validate().is_err());
        let options = QcdOptions { mu_m: Some(80.0), ..QcdOptions::default() };
        assert_eq!((options.mu_m_or(125.0), QcdOptions::default().mu_m_or(125.0)), (80.0, 125.0));
        use crate::types::HeavyQuark::{Bottom, Top};
        assert!(options.has_running_masses(Top) && options.has_running_masses(Bottom));
        let on_shell = QcdOptions { mass_scheme: Scheme::OnShell, yukawa_scheme: Scheme::OnShell, ..options };
        assert!(!on_shell.has_running_masses(Top) && !on_shell.has_running_masses(Bottom));
        let mixed = QcdOptions { bottom_mass_scheme: Some(Scheme::MsBar), ..on_shell };
        assert!(!mixed.has_running_masses(Top) && mixed.has_running_masses(Bottom));
        assert_eq!(mixed.schemes(Bottom), (Scheme::MsBar, Scheme::OnShell));
        assert_eq!(mixed.scheme_label(false), "top on-shell, bottom msbar");
        assert_eq!(mixed.scheme_label(true), "on-shell");
        assert_eq!(
            mixed.scheme_entries(),
            [
                ("mass_scheme", "on-shell"),
                ("yukawa_scheme", "on-shell"),
                ("bottom_mass_scheme", "msbar"),
                ("bottom_yukawa_scheme", "on-shell"),
            ]
        );
        for (_, name) in mixed.scheme_entries() {
            assert!(Scheme::parse(name).is_ok(), "{name}");
        }
    }

    #[test]
    fn heavy_quarks_counted_twice_are_flagged_from_their_flavour_on() {
        use crate::Contribution as C;
        let at = |nf: u8, contributions: &[C]| {
            QcdOptions { nf, ..QcdOptions::default() }.bottom_counted_twice(contributions.iter().copied())
        };
        let bottom = [C::TopLoop, C::BottomLoop, C::BottomTwoLoopQcd];
        // nf = 5: the bottom quark only, with the unchanged message.
        assert_eq!(
            at(5, &bottom).as_deref(),
            Some(
                "the bottom-mass piece(s) bottom, ybqcd are used with nf = 5: the bottom quark is \
                 then both one of the five massless flavours and a massive loop (possible double \
                 counting); use nf = 4 for a consistent four-flavour treatment"
            )
        );
        assert_eq!(at(5, &[C::TopLoop, C::TopTwoLoopQcd, C::Heft]), None);
        // nf = 6 includes the bottom quark too (it was missed), and the top quark.
        let six = at(6, &bottom).expect("nf = 6 flags the bottom pieces");
        assert!(six.contains("bottom, ybqcd are used with nf = 6") && six.contains("six massless"), "{six}");
        assert!(six.contains("the top-mass piece(s) top are used with nf = 6"), "{six}");
        let top = at(6, &[C::TopTwoLoopQcd, C::TopTwoLoopTopBubble, C::Heft]).expect("top pieces at nf = 6");
        assert!(top.contains("piece(s) ytmt, ytqcd are") && !top.contains("bottom-mass"), "{top}");
        // ybmt has both a massive bottom and a closed top loop.
        let both = at(6, &[C::BottomTwoLoopTopBubble]).expect("ybmt at nf = 6");
        assert!(both.contains("bottom-mass piece(s) ybmt") && both.contains("top-mass piece(s) ybmt"), "{both}");
        assert!(top.ends_with("use nf = 4 for a consistent four-flavour treatment"), "{top}");
        assert_eq!(at(6, &[C::Heft, C::EwW]), None);
        for nf in 0..5 {
            assert_eq!(at(nf, &bottom), None);
            assert_eq!(at(nf, &[C::TopLoop]), None);
        }
    }
}
