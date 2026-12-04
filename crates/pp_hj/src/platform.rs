//! What the platform of this build can do.
//!
//! pp_hj builds for WebAssembly (`wasm32-unknown-emscripten`, the Pyodide wheel of
//! `just wasm-wheel`), where a thread cannot be started: `std::thread::Builder::spawn` fails,
//! and so does every thread pool. Everything that would start one asks here first.
//!
//! The switch follows the **target**, not the `wasm` feature and not Symbolica's licence:
//! the `wasm` feature (Symbolica's pure-Rust arithmetic) also builds for the host, with
//! threads; and on wasm32 Symbolica reports itself licensed, so none of the branches that
//! keep an unlicensed process on one thread is taken there.

/// Whether this build can start threads. `false` on WebAssembly.
pub const THREADS: bool = !cfg!(target_family = "wasm");

/// Whether this build runs in a browser or another WebAssembly host (Pyodide).
pub const WEBASSEMBLY: bool = cfg!(target_family = "wasm");

/// The threads that a request for `requested` threads gets on this platform: `requested`
/// where threads exist, at most one where they do not.
pub fn threads(requested: usize) -> usize {
    if THREADS { requested } else { requested.min(1) }
}

/// The directory of this crate in the source tree it was built from (`data/` lies two levels
/// above it), where that tree can exist at run time: `None` in the WebAssembly build, whose
/// module runs in a browser and must not carry the directories of the machine that built it.
pub(crate) fn source_tree() -> Option<&'static std::path::Path> {
    #[cfg(not(target_family = "wasm"))]
    {
        Some(std::path::Path::new(env!("CARGO_MANIFEST_DIR")))
    }
    #[cfg(target_family = "wasm")]
    {
        None
    }
}

/// The name of this build in messages.
pub fn name() -> &'static str {
    if WEBASSEMBLY { "the WebAssembly build" } else { "this build" }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_request_is_clamped_only_without_threads() {
        assert_eq!(threads(0), 0);
        assert_eq!(threads(1), 1);
        assert_eq!(threads(8), if THREADS { 8 } else { 1 });
        assert_eq!(THREADS, !WEBASSEMBLY);
    }
}
