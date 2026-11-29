//! Steering of the QCD pieces: renormalisation inputs and the output mode.
//!
//! In the spirit of the plugin's parameters (`PPHJ_nf`, `MU_R`, `KmOSReplace`,
//! `KyOSReplace`, the `eps_order` of each vertex), adapted to one options value:
//!
//! | option           | plugin                         | default |
//! |------------------|--------------------------------|---------|
//! | `nf`             | `PPHJ_nf` (`nq`)               | 5 (the validation card) |
//! | `mu_r`           | `MU_R`                         | `MH` |
//! | `mass_scheme`    | `Kmos` (0 = MSbar, 1 = on-shell) | MSbar |
//! | `yukawa_scheme`  | `Kyos`                         | MSbar |
//! | `output`         | `UPDATE_LINLO_EPSORD`          | [`QcdOutput::AmplitudeOrders`] `{0, 0}` |
//!
//! The masses and Yukawa couplings are those of the [`crate::params::Parameters`]
//! (`MT`, `ymt`, `MB`, `ymb`, `MH`); [`crate::params::SmInputs::qcd_grid`] gives the masses
//! of the QCD boundary grid, the defaults of the QCD interfaces. In the MSbar schemes the
//! masses and Yukawa masses are the running values at `mu_r`, as in the plugin (nothing is
//! run). `alpha_s` is given per evaluation, as for every other contribution.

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
    /// `[|A1|^2]_k = sum_j A1^(j) conj A1^(k-j)`. The bilinear form is the
    /// four-dimensional (tHV) one of the tensor structures.
    Laurent {
        /// The order in `eps`.
        order: i8,
    },
    /// The IR-subtracted finite remainder at `eps -> 0` (Catani's operator on the
    /// one-loop amplitude, see [`crate::qcd`]). For terms with one-loop and HEFT pieces only
    /// it equals `AmplitudeOrders {0, 0}`.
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

/// The options of the QCD pieces (module documentation).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QcdOptions {
    /// Number of massless quark flavours `n_l` in the strong coupling and the loops
    /// (`PPHJ_nf`): the heavy quarks are decoupled. With a bottom-mass piece and `nf = 5`
    /// the bottom quark is counted twice (massless and massive), as in the plugin's
    /// validation card.
    pub nf: u8,
    /// Renormalisation scale in GeV; `None` means `MH`.
    pub mu_r: Option<f64>,
    /// Scheme of the heavy-quark masses in the propagators.
    pub mass_scheme: Scheme,
    /// Scheme of the Yukawa couplings.
    pub yukawa_scheme: Scheme,
    /// What a term evaluates to.
    pub output: QcdOutput,
}

impl Default for QcdOptions {
    fn default() -> Self {
        Self {
            nf: 5,
            mu_r: None,
            mass_scheme: Scheme::MsBar,
            yukawa_scheme: Scheme::MsBar,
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
        self.output.validate()
    }

    /// The renormalisation scale for a Higgs mass `mh`.
    pub fn mu_r_or(&self, mh: f64) -> f64 {
        self.mu_r.unwrap_or(mh)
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
    }
}
