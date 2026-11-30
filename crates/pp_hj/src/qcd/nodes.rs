//! QCD form factors at the points where the master integrals are stored: the exact nodes
//! of the boundary grid (point banks of schema version 2, `pp_hj_cache qcd`) and points
//! whose DiffExp vectors are given. No transport: every other point is refused.
//!
//! [`NodeProvider`] is the default provider [`super::grid_provider::GridProvider`] with
//! transports switched off ([`RegionPolicy::NodesOnly`]) and no bank directory searched
//! unless one is added: the same lookup (a requested point or mass ratio within a relative
//! [`NodeProvider::with_snap`] of a stored one, default [`DEFAULT_SNAP`]; the crossed point
//! through `t <-> u`), the same amplitude sets (`q~ g > H q~` from `qqhg2` with `FF1 <->
//! FF2`), ladder ([`NodeProvider::with_target`], default `1e-12`) and conversion to pp_hj's
//! normalisation, and its caches. It serves the two-loop pieces and the one-loop pieces at
//! `eps^0..eps^2` (the orders of `g g > H g` beyond `eps^0` that the closed forms of
//! [`super::one_loop`] do not give).

use std::path::Path;
use std::sync::Arc;

use symbolica::domains::float::Float;

use super::grid_provider::{GridProvider, GridProviderOptions};
use super::provider::{LaurentFormFactors, QcdFormFactorProvider, TwoLoopInputs};
use super::subprocess::Subprocess;
use crate::kinematics::KinematicsBatch;
use crate::masters::banks::{Mass, bank_files, default_bank_dirs};
use crate::masters::engine::{EngineOptions, RegionPolicy};
use crate::masters::System;
use crate::qcd_amplitude::labels::MassLabel;
use crate::qcd_amplitude::masters::DiffExpVector;
use crate::{Contribution, Error, Result};

pub use super::grid_provider::{amplitude_set, piece};

/// The default relative distance within which a requested point or mass ratio is taken
/// to be a stored one.
pub const DEFAULT_SNAP: f64 = 1e-13;

/// The largest number of results kept by a [`NodeProvider`].
pub const CACHE_ENTRIES: usize = super::grid_provider::DEFAULT_RESULT_ENTRIES;

/// The form factors at stored points (module documentation).
#[derive(Debug)]
pub struct NodeProvider {
    inner: GridProvider,
}

impl Default for NodeProvider {
    fn default() -> Self {
        Self::new()
    }
}

impl NodeProvider {
    /// An empty provider (add banks or vectors).
    pub fn new() -> Self {
        let options = GridProviderOptions {
            engine: EngineOptions {
                directories: Vec::new(),
                files: Vec::new(),
                snap: DEFAULT_SNAP,
                region: RegionPolicy::NodesOnly,
                ..EngineOptions::default()
            },
            target: 1e-12,
            mass_snap: DEFAULT_SNAP,
            result_entries: CACHE_ENTRIES,
            ..GridProviderOptions::default()
        };
        NodeProvider {
            inner: GridProvider::new(options),
        }
    }

    /// A provider over the QCD banks (`qcd-*.pphj`) of a directory, e.g. the shipped subset
    /// `data/cache/qcd` or the full banks of the release.
    ///
    /// # Errors
    /// An unreadable directory or bank; a directory without QCD banks.
    pub fn from_bank_dir(dir: &Path) -> Result<Self> {
        let provider = Self::new();
        provider.inner.add_bank_dir(dir)?;
        Ok(provider)
    }

    /// A provider over the QCD banks where pp_hj looks for them
    /// ([`crate::masters::banks::default_bank_dirs`]: the release assets installed in
    /// `$PP_HJ_CACHE_DIR/qcd`, else the shipped subset), per system and mass the first
    /// directory that has the bank (whole or in parts).
    ///
    /// # Errors
    /// An unreadable bank; no QCD bank at all.
    pub fn from_default_banks() -> Result<Self> {
        let directories = default_bank_dirs();
        let provider = Self::new();
        let mut added = 0;
        for system in System::ALL {
            for mass in Mass::ALL {
                for path in bank_files(&directories, system, mass) {
                    provider.inner.add_bank(&path)?;
                    added += 1;
                }
            }
        }
        if added == 0 {
            return Err(Error::Cache(format!(
                "no QCD banks in {}",
                directories.iter().map(|d| d.display().to_string()).collect::<Vec<_>>().join(", ")
            )));
        }
        Ok(provider)
    }

    /// The relative precision target of the form factors (each against its form factor's
    /// largest coefficient; default `1e-12`).
    pub fn with_target(mut self, target: f64) -> Self {
        self.inner.set_target(target);
        self
    }

    /// The largest MPFR precision of the ladder in bits (default 848).
    pub fn with_max_bits(mut self, bits: u32) -> Self {
        self.inner.set_max_bits(bits);
        self
    }

    /// The relative distance within which a requested point or mass ratio is taken to be a
    /// stored one (default [`DEFAULT_SNAP`]).
    pub fn with_snap(mut self, snap: f64) -> Self {
        self.inner.set_snap(snap);
        self
    }

    /// Add every `qcd-*.pphj` bank of a directory ([`Self::add_bank`]).
    ///
    /// # Errors
    /// As [`Self::add_bank`]; a directory without QCD banks.
    pub fn add_bank_dir(&mut self, dir: &Path) -> Result<()> {
        self.inner.add_bank_dir(dir)
    }

    /// Add a QCD point bank (schema version 2). The loop order is the file's family, the
    /// loop mass that of its mass ratio `pp4 = mH^2/m^2` (the grid's `12/23` for the top,
    /// `390625/441` for the bottom).
    ///
    /// # Errors
    /// An unreadable or empty bank, another family, or an unknown mass ratio.
    pub fn add_bank(&mut self, path: &Path) -> Result<()> {
        self.inner.add_bank(path)
    }

    /// Add a DiffExp vector of the top or bottom loop (`mass` [`MassLabel::Top`] or
    /// [`MassLabel::Bottom`]) at its point `(s, t, mH^2)/m^2`; one loop for 14 masters, two
    /// loops for 447.
    ///
    /// # Errors
    /// Another mass label or number of masters.
    pub fn insert(&mut self, mass: MassLabel, vector: DiffExpVector<Float>) -> Result<()> {
        let mass = match mass {
            MassLabel::Top => Mass::Top,
            MassLabel::Bottom => Mass::Bottom,
            _ => {
                return Err(Error::InvalidInput(
                    "a stored vector belongs to the top or the bottom loop".into(),
                ));
            }
        };
        self.inner.insert(mass, vector)
    }

    /// The number of stored vectors and bank records.
    pub fn len(&self) -> usize {
        self.inner.stored_len()
    }

    /// Whether nothing is stored.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The provider it restricts.
    pub fn grid_provider(&self) -> &GridProvider {
        &self.inner
    }
}

impl QcdFormFactorProvider for NodeProvider {
    fn prepare(
        &self,
        contributions: &[Contribution],
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<()> {
        self.inner.prepare(contributions, subprocess, points, inputs)
    }

    fn two_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        self.inner.two_loop(contribution, subprocess, points, inputs)
    }

    fn one_loop(
        &self,
        contribution: Contribution,
        subprocess: Subprocess,
        points: &KinematicsBatch<f64>,
        inputs: &TwoLoopInputs,
    ) -> Result<Vec<Result<LaurentFormFactors>>> {
        self.inner.one_loop(contribution, subprocess, points, inputs)
    }
}

/// A shared provider over the banks of a directory ([`NodeProvider::from_bank_dir`]).
///
/// # Errors
/// As [`NodeProvider::from_bank_dir`].
pub fn shared_from_bank_dir(dir: &Path) -> Result<Arc<NodeProvider>> {
    Ok(Arc::new(NodeProvider::from_bank_dir(dir)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::qcd_amplitude::coefficients::{AmplitudeSet, QcdPiece};

    #[test]
    fn pieces_and_sets() {
        assert_eq!(piece(Contribution::BottomTwoLoopTopBubble), Some(QcdPiece::BottomTopBubble));
        assert_eq!(piece(Contribution::Heft), None);
        assert_eq!(amplitude_set(Subprocess::GqbarHqbar), (AmplitudeSet::Qqhg2, true, true));
        assert!(NodeProvider::new().is_empty());
        assert_eq!(NodeProvider::new().grid_provider().region(), RegionPolicy::NodesOnly);
        // the shipped subset (or the installed banks): every system and mass
        let provider = NodeProvider::from_default_banks().unwrap();
        assert!(provider.len() >= 4 * 44);
    }
}
