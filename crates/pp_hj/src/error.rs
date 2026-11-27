//! Error type shared by all modules.

/// Failures of a `pp_hj` computation.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    /// The caller supplied inconsistent or unsupported input.
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// The phase-space point is outside the physical region or numerically degenerate.
    #[error("kinematics: {0}")]
    Kinematics(String),
    /// No cached boundary can reach the requested point, or the cache is incompatible.
    #[error("cache: {0}")]
    Cache(String),
    /// The requested accuracy could not be reached.
    #[error("accuracy: {0}")]
    Accuracy(String),
    /// The requested feature or parameter range is not implemented.
    #[error("unsupported: {0}")]
    Unsupported(String),
    /// A failure reported by the RustFlow transport engine.
    #[error("RustFlow: {0}")]
    RustFlow(#[from] symbolica_amflow::Error),
    /// A file could not be read or written.
    #[error("I/O: {0}")]
    Io(#[from] std::io::Error),
}

/// Result alias used throughout the crate.
pub type Result<T> = std::result::Result<T, Error>;
