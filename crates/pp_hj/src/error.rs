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
    /// A bank of master integrals that the request needs is not installed (for example the
    /// QCD grid before `pp_hj_cache qcd fetch`). It concerns every point of a request.
    #[error("missing bank: {0}")]
    MissingBank(String),
    /// A transport of master integrals could not carry the boundary values to the point
    /// (RustFlow refused or failed a segment).
    #[error("transport: {0}")]
    Transport(String),
    /// A computation used up its budget (a deterministic work limit, or the wall-clock cap
    /// behind it) before it reached the point; the message names the budget and how to
    /// raise it.
    #[error("budget: {0}")]
    Budget(String),
    /// The requested accuracy could not be reached.
    #[error("accuracy: {0}")]
    Accuracy(String),
    /// The requested feature or parameter range is not implemented.
    #[error("unsupported: {0}")]
    Unsupported(String),
    /// The computation was cancelled ([`crate::progress::Monitor::cancel`]) before it
    /// finished; nothing partial is returned, and the calculator stays usable.
    #[error("cancelled: {0}")]
    Cancelled(String),
    /// A failure reported by the RustFlow transport engine.
    #[error("RustFlow: {0}")]
    RustFlow(#[from] symbolica_amflow::Error),
    /// A file could not be read or written.
    #[error("I/O: {0}")]
    Io(#[from] std::io::Error),
}

/// Result alias used throughout the crate.
pub type Result<T> = std::result::Result<T, Error>;

/// The kind of an [`Error`]: what a failure reported per point (as a message) keeps, so
/// that it can be raised again as an error of the same kind ([`ErrorKind::with_message`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ErrorKind {
    /// [`Error::InvalidInput`].
    InvalidInput,
    /// [`Error::Kinematics`].
    Kinematics,
    /// [`Error::Cache`].
    Cache,
    /// [`Error::MissingBank`].
    MissingBank,
    /// [`Error::Transport`].
    Transport,
    /// [`Error::Budget`].
    Budget,
    /// [`Error::Accuracy`].
    Accuracy,
    /// [`Error::Unsupported`].
    Unsupported,
    /// [`Error::Cancelled`].
    Cancelled,
    /// [`Error::RustFlow`] (raised again as [`Error::Cache`]: the transport could not serve
    /// the point).
    RustFlow,
    /// [`Error::Io`] (raised again as [`Error::Cache`]).
    Io,
}

impl Error {
    /// The kind of the error.
    pub fn kind(&self) -> ErrorKind {
        match self {
            Error::InvalidInput(_) => ErrorKind::InvalidInput,
            Error::Kinematics(_) => ErrorKind::Kinematics,
            Error::Cache(_) => ErrorKind::Cache,
            Error::MissingBank(_) => ErrorKind::MissingBank,
            Error::Transport(_) => ErrorKind::Transport,
            Error::Budget(_) => ErrorKind::Budget,
            Error::Accuracy(_) => ErrorKind::Accuracy,
            Error::Unsupported(_) => ErrorKind::Unsupported,
            Error::Cancelled(_) => ErrorKind::Cancelled,
            Error::RustFlow(_) => ErrorKind::RustFlow,
            Error::Io(_) => ErrorKind::Io,
        }
    }

    /// The message of the error without its kind's prefix (the text of the variant).
    pub fn message(&self) -> String {
        match self {
            Error::InvalidInput(m)
            | Error::Kinematics(m)
            | Error::Cache(m)
            | Error::MissingBank(m)
            | Error::Transport(m)
            | Error::Budget(m)
            | Error::Accuracy(m)
            | Error::Unsupported(m)
            | Error::Cancelled(m) => m.clone(),
            other => other.to_string(),
        }
    }
}

impl ErrorKind {
    /// An error of this kind with the given message.
    pub fn with_message(self, message: impl Into<String>) -> Error {
        let message = message.into();
        match self {
            ErrorKind::InvalidInput => Error::InvalidInput(message),
            ErrorKind::Kinematics => Error::Kinematics(message),
            ErrorKind::MissingBank => Error::MissingBank(message),
            ErrorKind::Transport => Error::Transport(message),
            ErrorKind::Budget => Error::Budget(message),
            ErrorKind::Accuracy => Error::Accuracy(message),
            ErrorKind::Unsupported => Error::Unsupported(message),
            ErrorKind::Cancelled => Error::Cancelled(message),
            ErrorKind::Cache | ErrorKind::RustFlow | ErrorKind::Io => Error::Cache(message),
        }
    }
}
