//! The transport kernel of a QCD system between processes: its exact connection in the
//! evaluator cache.
//!
//! Building a kernel ([`super::kernel`]) is RustFlow's exact preparation of the system's
//! connection and then the kernel made from it in milliseconds. The prepared connection is
//! written to pp_hj's evaluator cache directory ([`crate::ew::projection::evaluator_cache_dir`]:
//! `$PP_HJ_EVALUATOR_CACHE`, `$XDG_CACHE_HOME/pp_hj` or `~/.cache/pp_hj`; `off` disables it) as
//! `transport-kernel-<system>-<key>.bin`, and a later process reads it instead of preparing it,
//! without parsing the equations. (Sizes and times are in [`super::kernel`], not here: this
//! file is part of the key, and a reworded sentence must not make every installation build its
//! kernels again.)
//!
//! The key covers what the connection depends on: the shipped equations (their compressed
//! document, byte for byte), the epsilon orders, the namespace of the kernel's symbols, the
//! Symbolica version, RustFlow's format version and source digest
//! ([`PreparedAlgebraicConnection::SOURCE_DIGEST`]: installations with different RustFlow
//! sources sharing a directory keep files of their own), and the recipe: this file and
//! [`super::systems`], which parses the equations and makes the system. A file is used only
//! if RustFlow reads it: its hash, format version, source digest and key, the symbols,
//! dimension and orders of the system, and every index of its data are checked
//! ([`PreparedAlgebraicConnection::from_bytes`]). Otherwise, and when the directory cannot
//! be read or written, the kernel is built as without a cache; nothing fails.
//!
//! Writes are atomic (a temporary file of the writer's own, then a rename), so processes
//! that share the directory see a whole file or none, and two that write the same key write
//! the same bytes. A file that is read is touched (its modification time set to now); when
//! a kernel file is stored, the kernel files of other keys that no process has read for
//! [`STALE_EVALUATOR_AGE`] (30 days, as for the projection's files) and temporary files of
//! interrupted writers older than a day are removed. The browser page keeps the directory in
//! the browser's storage and removes what no visit used for as long (`example/_display.py`).

use std::path::{Path, PathBuf};
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Duration;

use symbolica::atom::{Atom, AtomView, Symbol};
use symbolica_amflow::RunContext;
use symbolica_amflow::algebraic::{ConnectionSignature, PreparedAlgebraicConnection};

use super::systems::{ParsedSystem, System};
use crate::ew::projection::STALE_EVALUATOR_AGE;
use crate::qcd_amplitude::masters::ORDERS;
use crate::{Error, Result};

/// The first part of the key of every kernel file.
const MAGIC: &[u8] = b"pp_hj transport kernel v1\n";

/// What decides how the connection is built from the shipped document: this file and the
/// one that parses the document and makes the system.
const RECIPE: &str = concat!(include_str!("kernel_file.rs"), include_str!("systems.rs"));

/// How the names of kernel files and of their writers' temporary files begin.
const PREFIX: &str = "transport-kernel-";

/// The coordinates of both systems, in the order of their documents (which
/// [`super::systems::SystemDocument::validate`] requires).
const VARIABLES: [&str; 3] = ["pp4", "s", "t"];

/// The namespace of the symbols of the kernel of `system`: its own, apart from those of the
/// general route.
pub fn namespace(system: System) -> String {
    format!("pp_hj_qcd_kernel_{}", system.name().replace('-', "_"))
}

/// The epsilon orders a kernel holds: those of the masters (the shipped matrices have as
/// many).
pub fn orders() -> usize {
    ORDERS
}

/// The key of the kernel file of `system` (32 hexadecimal digits; module documentation).
pub fn key(system: System) -> &'static str {
    static KEYS: [OnceLock<String>; 2] = [const { OnceLock::new() }; 2];
    let cell = &KEYS[match system {
        System::OneLoop => 0,
        System::TwoLoop => 1,
    }];
    cell.get_or_init(|| {
        let mut hasher = blake3::Hasher::new();
        let mut put = |bytes: &[u8]| {
            hasher.update(&(bytes.len() as u64).to_le_bytes());
            hasher.update(bytes);
        };
        put(MAGIC);
        put(system.name().as_bytes());
        put(system.compressed_document());
        put(&(orders() as u64).to_le_bytes());
        put(namespace(system).as_bytes());
        put(symbolica::license::LicenseManager::get_version().as_bytes());
        put(&PreparedAlgebraicConnection::FORMAT_VERSION.to_le_bytes());
        put(PreparedAlgebraicConnection::SOURCE_DIGEST.as_bytes());
        put(RECIPE.as_bytes());
        hasher.finalize().to_hex()[..32].to_owned()
    })
}

/// The kernel file of `system` in the cache directory `directory`.
pub fn file(directory: &Path, system: System) -> PathBuf {
    directory.join(format!("{PREFIX}{}-{}.bin", system.name(), key(system)))
}

/// Whether the cache directory `directory` holds a kernel file of `system` (it is read then,
/// and the kernel is built all the same if the file fails its checks).
pub fn is_stored(directory: &Path, system: System) -> bool {
    file(directory, system).is_file()
}

/// The exact connection of a system with the symbols of its kernel: the coordinates
/// `pp4, s, t` and the registered roots, in the order of the document.
pub struct Prepared {
    /// The connection.
    pub connection: PreparedAlgebraicConnection,
    /// The coordinates.
    pub variables: Vec<Symbol>,
    /// The roots.
    pub roots: Vec<Symbol>,
}

/// Prepare the connection of `system` from the shipped equations, parsed in the kernel's
/// namespace, through all [`orders`], on `workers` threads (more than one needs a Symbolica
/// licence); `context` cancels it between its conversions.
///
/// # Errors
/// A document that cannot be parsed, and RustFlow's errors (a cancellation among them).
pub fn prepare(system: System, workers: usize, context: &RunContext) -> Result<Prepared> {
    let parsed = ParsedSystem::load(system, &namespace(system))?;
    let order = parsed.orders.max(orders()) - 1;
    let connection = parsed.kinematic_system().prepare_connection(order, workers, context)?;
    Ok(Prepared {
        connection,
        variables: parsed.variables.clone(),
        roots: parsed.roots.iter().map(|root| root.symbol).collect(),
    })
}

/// The symbols of the kernel of `system`, made by name in its namespace as the parse of its
/// document makes them, and the signature RustFlow checks a stored connection against: no
/// matrix entry is parsed. The names are those that the document's validation requires
/// (coordinates `pp4, s, t`, roots `r1, r2, ...`, the regulator `eps`); the unit tests
/// compare the signature with that of the parsed system. RustFlow matches the coordinates by
/// name, so the order in which this process made their symbols does not matter.
///
/// # Errors
/// A name that does not parse as a symbol.
pub fn signature(system: System) -> Result<(ConnectionSignature, Vec<Symbol>, Vec<Symbol>)> {
    let namespace = namespace(system);
    let symbol = |name: &str| -> Result<Symbol> {
        let atom = Atom::parse(name, namespace.clone(), Default::default())
            .map_err(|error| Error::InvalidInput(format!("{system}: cannot parse '{name}': {error}")))?;
        match atom.as_view() {
            AtomView::Var(variable) => Ok(variable.get_symbol()),
            _ => Err(Error::InvalidInput(format!("{name} is not a symbol"))),
        }
    };
    let variables = VARIABLES.iter().map(|name| symbol(name)).collect::<Result<Vec<_>>>()?;
    let roots = (1..=system.root_count()).map(|k| symbol(&format!("r{k}"))).collect::<Result<Vec<_>>>()?;
    let signature = ConnectionSignature {
        epsilon: symbol("eps")?,
        variables: variables.clone(),
        roots: roots.clone(),
        dimension: system.dimension(),
        order: orders() - 1,
    };
    Ok((signature, variables, roots))
}

/// The connection of `system` from its kernel file in `directory`, which is then touched;
/// stale kernel files there are removed as after a store (a process that only reads would
/// otherwise keep the file of an earlier installation for good). `Ok(None)` when there is
/// none; `Err` with the reason when it cannot be read or RustFlow refuses it.
pub fn read(directory: &Path, system: System) -> std::result::Result<Option<Prepared>, String> {
    let path = file(directory, system);
    let bytes = match std::fs::read(&path) {
        Ok(bytes) => bytes,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(format!("{}: {error}", path.display())),
    };
    let (signature, variables, roots) = signature(system).map_err(|error| error.to_string())?;
    let connection = PreparedAlgebraicConnection::from_bytes(&bytes, &signature, key(system).as_bytes())
        .map_err(|error| error.to_string())?;
    touch(&path);
    prune_stale(directory, &path, STALE_EVALUATOR_AGE);
    Ok(Some(Prepared {
        connection,
        variables,
        roots,
    }))
}

/// Write the connection of `system` to its kernel file in `directory` (made if missing),
/// atomically, and remove stale kernel files there. Returns the file.
pub fn store(directory: &Path, system: System, connection: &PreparedAlgebraicConnection) -> std::result::Result<PathBuf, String> {
    static NEXT: AtomicU64 = AtomicU64::new(0);
    std::fs::create_dir_all(directory).map_err(|error| format!("{}: {error}", directory.display()))?;
    let bytes = connection.to_bytes(key(system).as_bytes()).map_err(|error| error.to_string())?;
    let path = file(directory, system);
    let stamp = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_nanos());
    let temporary = directory.join(format!(
        ".{PREFIX}{}.{}.{stamp}.{}.tmp",
        system.name(),
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    std::fs::write(&temporary, &bytes).map_err(|error| {
        let _ = std::fs::remove_file(&temporary);
        format!("{}: {error}", temporary.display())
    })?;
    std::fs::rename(&temporary, &path).map_err(|error| {
        let _ = std::fs::remove_file(&temporary);
        format!("{}: {error}", path.display())
    })?;
    prune_stale(directory, &path, STALE_EVALUATOR_AGE);
    Ok(path)
}

/// Mark a kernel file as in use (its modification time is what [`prune_stale`] and the
/// browser page read); failures (a read-only directory) are ignored.
fn touch(path: &Path) {
    if let Ok(file) = std::fs::OpenOptions::new().append(true).open(path) {
        let _ = file.set_modified(std::time::SystemTime::now());
    }
}

/// Remove the kernel files of `directory` other than `current` that were not touched for
/// `age`, and temporary files of interrupted writers older than a day. Returns the removed
/// paths; errors are ignored (another process may remove the same file). Other files of the
/// directory are not looked at.
fn prune_stale(directory: &Path, current: &Path, age: Duration) -> Vec<PathBuf> {
    let now = std::time::SystemTime::now();
    let Ok(entries) = std::fs::read_dir(directory) else {
        return Vec::new();
    };
    let mut removed = Vec::new();
    for entry in entries.flatten() {
        let path = entry.path();
        let Some(name) = path.file_name().and_then(|name| name.to_str()) else {
            continue;
        };
        let limit = if name.starts_with(PREFIX) && name.ends_with(".bin") {
            age
        } else if name.strip_prefix('.').is_some_and(|rest| rest.starts_with(PREFIX)) && name.ends_with(".tmp") {
            Duration::from_secs(24 * 3600)
        } else {
            continue;
        };
        if path == current {
            continue;
        }
        let stale = entry
            .metadata()
            .and_then(|metadata| metadata.modified())
            .ok()
            .and_then(|modified| now.duration_since(modified).ok())
            .is_some_and(|elapsed| elapsed > limit);
        if stale && std::fs::remove_file(&path).is_ok() {
            removed.push(path);
        }
    }
    removed
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::masters::test_support::symbolic;

    /// The signature made from the names, without the equations, is that of the parsed
    /// system, and so are the symbols of the kernel, in their order: a read needs no parse.
    fn signature_of_the_names(system: System) {
        let (signature, variables, roots) = signature(system).unwrap();
        let parsed = ParsedSystem::load(system, &namespace(system)).unwrap();
        let mut expected = parsed.kinematic_system().connection_signature(parsed.orders.max(orders()) - 1);
        let mut variables_sorted = signature.variables.clone();
        variables_sorted.sort();
        expected.variables.sort();
        assert_eq!((&signature.epsilon, &signature.roots, signature.dimension, signature.order), (
            &expected.epsilon,
            &expected.roots,
            expected.dimension,
            expected.order
        ));
        assert_eq!(variables_sorted, expected.variables);
        assert_eq!(variables, parsed.variables);
        assert_eq!(roots, parsed.roots.iter().map(|root| root.symbol).collect::<Vec<_>>());
    }

    #[test]
    fn a_read_needs_no_parse_of_the_equations() {
        symbolic(|| {
            signature_of_the_names(System::OneLoop);
            signature_of_the_names(System::TwoLoop);
        });
    }

    #[test]
    fn keys_cover_the_system_and_name_files_of_their_own() {
        let (one, two) = (key(System::OneLoop), key(System::TwoLoop));
        assert_ne!(one, two);
        assert_eq!(one.len(), 32);
        assert!(one.bytes().all(|b| b.is_ascii_hexdigit()));
        let directory = Path::new("/cache");
        let name = file(directory, System::TwoLoop);
        assert_eq!(name.parent(), Some(directory));
        assert_eq!(name.file_name().unwrap().to_str().unwrap(), format!("transport-kernel-qcd-2l-{two}.bin"));
    }

    #[test]
    fn stale_kernel_files_go_and_nothing_else() {
        let directory = std::env::temp_dir().join(format!("pp_hj-kernel-prune-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let write = |name: &str, days: u64| {
            let path = directory.join(name);
            std::fs::write(&path, b"x").unwrap();
            let file = std::fs::OpenOptions::new().append(true).open(&path).unwrap();
            file.set_modified(std::time::SystemTime::now() - Duration::from_secs(days * 24 * 3600)).unwrap();
            path
        };
        let current = write("transport-kernel-qcd-2l-current.bin", 40);
        let other_system = write("transport-kernel-qcd-1l-used.bin", 2);
        let stale = write("transport-kernel-qcd-2l-old.bin", 31);
        let temporary = write(".transport-kernel-qcd-2l.1.2.3.tmp", 2);
        let fresh_temporary = write(".transport-kernel-qcd-2l.4.5.6.tmp", 0);
        let others = [write("projection-old.bin", 90), write("qcd-gghg-2l-old.bin", 90), write("notes.txt", 90)];
        let mut removed = prune_stale(&directory, &current, STALE_EVALUATOR_AGE);
        removed.sort();
        let mut expected = vec![stale, temporary];
        expected.sort();
        assert_eq!(removed, expected);
        for kept in [&current, &other_system, &fresh_temporary].into_iter().chain(&others) {
            assert!(kept.is_file(), "{} was removed", kept.display());
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
