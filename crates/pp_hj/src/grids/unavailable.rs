//! [`fetch`], [`install`] and [`pack`] of a build without the cargo feature `grid-archives`
//! (the WebAssembly build for the browser): the same signatures, and an
//! [`Error::Unsupported`] that says what the build runs on instead.
//!
//! Left out with the feature: the archive reader and writer (tar, zstd), the download (a
//! `curl` subprocess) and the threads that check and hash files. A grid directory that is
//! there (`PP_HJ_CACHE_DIR`) is still read, reported and verified.

use super::types::{FetchOptions, InstallOptions, InstallReport, PackOptions, PackReport};
use crate::{Error, Result};

/// The error of `operation` (`fetch`, `install` or `pack`).
fn unavailable(operation: &str) -> Error {
    let build = if crate::platform::WEBASSEMBLY {
        "the WebAssembly build of pp_hj, which runs in the browser on the data it ships (the electroweak bank and \
         the 44 QCD nodes): it has no grid archives, no download and no installation. The two-loop QCD pieces are \
         available at those nodes and, transported from them, elsewhere (slower than with the grid); use a native \
         installation of pp_hj for the grid"
    } else {
        "this build of pp_hj, which was compiled without the cargo feature `grid-archives`"
    };
    Error::Unsupported(format!("pp_hj grids {operation} is not part of {build}"))
}

/// Download and install the official grid: not in this build.
///
/// # Errors
/// Always [`Error::Unsupported`].
pub fn fetch(_options: &FetchOptions) -> Result<InstallReport> {
    Err(unavailable("fetch"))
}

/// Install a grid archive: not in this build.
///
/// # Errors
/// Always [`Error::Unsupported`].
pub fn install(_source: &str, _options: &InstallOptions) -> Result<InstallReport> {
    Err(unavailable("install"))
}

/// Pack the grid into an archive: not in this build.
///
/// # Errors
/// Always [`Error::Unsupported`].
pub fn pack(_options: &PackOptions) -> Result<PackReport> {
    Err(unavailable("pack"))
}
