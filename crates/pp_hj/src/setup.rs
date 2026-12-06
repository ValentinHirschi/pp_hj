//! The set-up stages of pp_hj: what each builds, in the words a progress display shows,
//! and what it took where we measured it.
//!
//! A set-up stage is a construction made once, by the first call that needs it
//! ([`crate::progress`], "Set-up stages"). There are four, and nothing else in pp_hj takes
//! more than about a second before the first point of a call:
//!
//! | stage | made by | kept |
//! |---|---|---|
//! | the compiled coefficient functions of a subprocess at one or two loops ([`coefficients`]) | the first evaluation of a QCD piece of that subprocess and loop order | by the process, and in the evaluator cache of the machine |
//! | the electroweak engine, with the compiled projection onto the form factors ([`electroweak_engine`]) | the first evaluation of a calculator with the W or Z amplitudes | the engine by its calculator; the projection by the process, and in the evaluator cache |
//! | a transport kernel ([`transport_kernel`]) | the first QCD point of the process that is not a stored node, per loop order | by the process, and its exact data in the evaluator cache of the machine |
//! | the differential equations of the general route ([`general_route`]) | the first transport of the process with `qcd_transport = general`, per loop order and for each way the mass ratio enters ([`RouteMass`]: a coordinate, or one of the grid's two values) | by the process |
//!
//! The evaluator cache is a directory on disk natively
//! ([`crate::ew::projection::evaluator_cache_dir`]). In the browser build it lies in the
//! memory of the page: there the process is the page, and everything is built again at the
//! next visit, unless the page keeps that directory in the storage of the browser. A page
//! that does says so with the environment variable [`KEPT_VARIABLE`], and the sentences
//! then read "once in this browser" instead of "once per visit of the page". The compiled
//! evaluators are in that cache, and the exact data of a transport kernel, from which a later
//! process makes the kernel in a fraction of a second ([`crate::masters::kernel_file`]); the
//! general route's equations are built once per process, which is once per visit of the
//! page, whatever the page keeps.
//!
//! The durations are what the stages took in our own runs: the browser build in the page of
//! `just wasm-notebook` in Chromium and under Node, the native build on one core, all on one
//! loaded host (2 x AMD EPYC 9754). Each is one range, which covers every run we made that
//! no other job of ours disturbed, and the documents quote the same range wherever they
//! speak of the stage. They tell a reader whether to expect a second or a
//! minute; they are not bounds, and another browser or machine can take several times as
//! long. A stage that takes less than about a second states none. DOCUMENTATION.md, "The
//! browser build", has the measurements.
//!
//! The wording lives here, apart from the code that compiles the evaluators: the cache keys
//! of the compiled evaluators cover the source files that build them, and a reworded
//! sentence must not make every installation compile again.

use crate::masters::banks::Mass;
use crate::platform::WEBASSEMBLY;
use crate::progress::{Kept, Setup, SetupKind};
use crate::qcd_amplitude::coefficients::AmplitudeSet;

/// `one-loop` or `two-loop`.
fn loop_word(loops: u8) -> &'static str {
    if loops <= 1 { "one-loop" } else { "two-loop" }
}

/// Environment variable by which the host of the browser build says that it keeps the
/// evaluator cache directory between visits (any value but an empty one): a page that
/// mounts the directory on the storage of the browser and writes it back. pp_hj only words
/// its sentences by it. Natively the cache is a directory on disk and the variable means
/// nothing.
pub const KEPT_VARIABLE: &str = "PP_HJ_EVALUATOR_CACHE_KEPT";

/// Where a compiled evaluator stays once it is built: in the evaluator cache when that
/// outlives the process (natively a directory on disk; in the browser build when the page
/// keeps it, [`KEPT_VARIABLE`]) and a file can be stored there, else with the process (a
/// page that keeps nothing, a process whose cache is switched off, a cache directory that
/// cannot be made or written).
pub(crate) fn compiled_kept() -> Kept {
    let outlives = if WEBASSEMBLY { std::env::var_os(KEPT_VARIABLE).is_some_and(|value| !value.is_empty()) } else { true };
    let stores = outlives && crate::ew::projection::evaluator_cache_dir().is_some_and(|directory| takes_files(&directory));
    if stores { Kept::Machine } else { Kept::Process }
}

/// Whether a file can be stored in the evaluator cache `directory`, tried as the store of a
/// compiled evaluator does it: the directory is made if it is missing, and a temporary file
/// is written there, empty here and removed at once. A directory that is read-only, or
/// whose path cannot be made, takes none: every process then compiles for itself, and its
/// sentences must not promise "once on this machine".
fn takes_files(directory: &std::path::Path) -> bool {
    if std::fs::create_dir_all(directory).is_err() {
        return false;
    }
    let stamp = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_nanos());
    let probe = directory.join(format!(".probe.{}.{stamp}.tmp", std::process::id()));
    let written = std::fs::write(&probe, b"").is_ok();
    let _ = std::fs::remove_file(&probe);
    written
}

/// The subprocess whose amplitudes a set holds, as the titles of the calls name it. The
/// crossings of a quark channel use the set of that channel.
pub fn subject(set: AmplitudeSet) -> &'static str {
    match set {
        AmplitudeSet::Gghg => "g g > H g",
        AmplitudeSet::Qqhg1 => "q q~ > H g",
        AmplitudeSet::Qqhg2 => "q g > H q",
    }
}

/// The compiled coefficient functions of `set` at `loops`: compiled, or with `cached` read
/// from the evaluator cache. An announcement goes by the files it finds there; a file that
/// fails its checks is compiled again, and the stage is then recorded as compiled.
pub fn coefficients(set: AmplitudeSet, loops: u8, cached: bool) -> Setup {
    let (order, subject) = (loop_word(loops), subject(set));
    let large = set == AmplitudeSet::Gghg && loops >= 2;
    let (doing, done, kept) = if cached {
        (
            format!("reading the compiled {order} coefficient functions of {subject} from the evaluator cache for their first use"),
            format!("read the compiled {order} coefficient functions of {subject} from the evaluator cache"),
            Kept::Process,
        )
    } else {
        (
            format!("compiling the {order} coefficient functions of {subject} for their first use"),
            format!("compiled the {order} coefficient functions of {subject}"),
            compiled_kept(),
        )
    };
    // The two-loop functions of g g > H g are forty times the size of any other set. Reading
    // a set back takes less than a second on either build, and the other compilations less
    // than a second natively: no duration for those.
    let (measured, cost) = match (WEBASSEMBLY, large, cached) {
        (true, true, false) => (Some("30 to 50 s"), Some("memory grows by about 0.9 GiB")),
        (true, false, false) if loops >= 2 => (Some("about 1 s"), None),
        (false, true, false) => (Some("22 to 32 s"), None),
        _ => (None, None),
    };
    Setup {
        kind: SetupKind::Coefficients,
        loops: loops.clamp(1, 2),
        subject: subject.to_owned(),
        doing,
        done,
        kept,
        measured,
        cost,
    }
}

/// What the first electroweak evaluation of a calculator finds of the compiled projection
/// onto the form factors, which every electroweak engine of the process shares. A file of
/// the evaluator cache that fails its checks is compiled again: the stage is then recorded
/// as `Missing`, whatever was announced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProjectionAt {
    /// Built by an earlier engine of this process.
    Built,
    /// In the evaluator cache: read.
    Cached,
    /// Nowhere yet: compiled.
    Missing,
}

/// The electroweak engine of a calculator (two-loop amplitudes with W and Z), and with it
/// the projection when the process has none yet.
pub fn electroweak_engine(projection: ProjectionAt) -> Setup {
    let (doing, done, kept, measured) = match projection {
        ProjectionAt::Built => (
            "building the electroweak engine of this calculator",
            "built the electroweak engine of this calculator",
            Kept::Calculator,
            if WEBASSEMBLY { Some("about 1 s") } else { None },
        ),
        ProjectionAt::Cached => (
            "building the electroweak engine, whose compiled projection onto the form factors is read from the evaluator cache",
            "built the electroweak engine and read its compiled projection onto the form factors from the evaluator cache",
            Kept::Process,
            if WEBASSEMBLY { Some("1 to 2 s") } else { None },
        ),
        ProjectionAt::Missing => (
            "building the electroweak engine, whose projection onto the form factors is compiled first",
            "built the electroweak engine and compiled its projection onto the form factors",
            compiled_kept(),
            if WEBASSEMBLY { Some("11 to 18 s") } else { Some("7 to 9 s") },
        ),
    };
    Setup {
        kind: SetupKind::ElectroweakEngine,
        loops: 2,
        subject: String::new(),
        doing: doing.to_owned(),
        done: done.to_owned(),
        kept,
        measured,
        cost: None,
    }
}

/// The transport kernel of the QCD master integrals at `loops`: one for the process, which
/// every calculator uses ([`crate::masters::kernel`]). Built on `workers` threads, which stores
/// its exact data in the evaluator cache where that outlives the process; or with `stored`
/// read from there ([`crate::masters::kernel_file`]). An announcement goes by the file it
/// finds there; a file that fails its checks is built again, and the stage is then recorded
/// as built.
pub fn transport_kernel(loops: u8, workers: usize, stored: bool) -> Setup {
    let order = loop_word(loops);
    if stored {
        // about a tenth of a second natively, without parsing the equations
        return Setup {
            kind: SetupKind::TransportKernel,
            loops: loops.clamp(1, 2),
            subject: String::new(),
            doing: format!("reading the {order} transport kernel from the evaluator cache"),
            done: format!("read the {order} transport kernel from the evaluator cache"),
            kept: Kept::Process,
            measured: None,
            cost: None,
        };
    }
    let threads = format!("{workers} thread{}", if workers == 1 { "" } else { "s" });
    // the one-loop kernel takes a tenth of a second; natively the two-loop one was measured
    // on one thread and on the eight of the examples
    let measured = match (WEBASSEMBLY, loops >= 2, workers) {
        (true, true, _) => Some("60 to 90 s"),
        (false, true, 1) => Some("42 to 54 s"),
        (false, true, 8) => Some("11 to 17 s"),
        _ => None,
    };
    Setup {
        kind: SetupKind::TransportKernel,
        loops: loops.clamp(1, 2),
        subject: String::new(),
        doing: format!("building the {order} transport kernel on {threads}"),
        done: format!("built the {order} transport kernel on {threads}"),
        kept: compiled_kept(),
        measured,
        cost: None,
    }
}

/// How the mass ratio `mH^2/m^2` enters the differential equations of a general route: the
/// general route has a set of equations for each
/// ([`crate::masters::engine::GeneralRouteTransport`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RouteMass {
    /// As a coordinate, for transports that change it.
    Coordinate,
    /// At the value of the grid for this quark, substituted.
    Grid(Mass),
    /// At another value, substituted: the equations of one calculator (the engine asks for
    /// none: the records of the banks are at the grid's two values).
    Other,
}

impl RouteMass {
    /// Whether the equations are those of the process, which every calculator uses: all but
    /// those at a mass ratio that is not the grid's, of which there can be any number.
    pub fn shared(self) -> bool {
        self != RouteMass::Other
    }
}

/// The differential equations of the master integrals at `loops` as the general route
/// takes them (`qcd_transport = general`, for validation), for the mass ratio `mass`: one
/// set for the process ([`RouteMass::shared`]), or one for the calculator.
pub fn general_route(loops: u8, mass: RouteMass) -> Setup {
    let order = loop_word(loops);
    let (subject, at) = match mass {
        RouteMass::Coordinate => ("any mass".to_owned(), "with the mass ratio as a coordinate".to_owned()),
        RouteMass::Grid(mass) => (format!("{} mass", mass.name()), format!("at the {} mass", mass.name())),
        RouteMass::Other => ("another mass".to_owned(), "at a mass ratio of its own".to_owned()),
    };
    let (whose, kept) = if mass.shared() { ("", Kept::Process) } else { (" of this calculator", Kept::Calculator) };
    Setup {
        kind: SetupKind::GeneralRoute,
        loops: loops.clamp(1, 2),
        subject,
        doing: format!("preparing the {order} differential equations{whose} for the general route {at}"),
        done: format!("prepared the {order} differential equations{whose} for the general route {at}"),
        kept,
        measured: if WEBASSEMBLY && loops >= 2 { Some("about a minute") } else { None },
        cost: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_announcement_says_what_is_built_that_it_is_built_once_and_what_it_took() {
        let compile = coefficients(AmplitudeSet::Gghg, 2, false);
        let text = compile.announcement();
        assert!(text.starts_with("compiling the two-loop coefficient functions of g g > H g for their first use, once "), "{text}");
        assert!(text.contains(" in our measurements"), "{text}");
        assert_eq!((compile.kind, compile.loops, compile.subject.as_str()), (SetupKind::Coefficients, 2, "g g > H g"));
        // compiled evaluators stay in the evaluator cache where that outlives the process: a
        // directory on disk natively, the storage of the browser where a page keeps it
        assert!(matches!(compile.kept, Kept::Machine | Kept::Process));
        let kept = if WEBASSEMBLY { "once in this browser" } else { "once on this machine" };
        assert_eq!(compile.kept == Kept::Machine, text.contains(kept));
        assert_eq!(compile.kept == Kept::Process, text.contains(Kept::Process.once()));
        // read from the cache: once per process, and not the half minute of a compilation
        let read = coefficients(AmplitudeSet::Gghg, 2, true);
        assert!(
            read.announcement()
                .starts_with("reading the compiled two-loop coefficient functions of g g > H g from the evaluator cache for their first use, once per ")
        );
        assert_eq!(read.kept, Kept::Process);
        assert_ne!(read.measured, compile.measured);
        // every set names its subprocess; the small sets promise no minute
        for (set, name) in [(AmplitudeSet::Qqhg1, "q q~ > H g"), (AmplitudeSet::Qqhg2, "q g > H q")] {
            let setup = coefficients(set, 2, false);
            assert!(setup.doing.contains(name) && setup.done.ends_with(name) && setup.done.starts_with("compiled the two-loop"), "{setup:?}");
            assert_ne!(setup.measured, compile.measured);
            assert_eq!(coefficients(set, 1, false).loops, 1);
        }
    }

    #[test]
    fn the_other_stages_name_what_they_build_and_for_whom() {
        let first = electroweak_engine(ProjectionAt::Missing);
        assert!(first.announcement().contains("electroweak engine") && first.announcement().contains("compiled first, once "));
        assert!(first.measured.is_some() && first.loops == 2);
        let later = electroweak_engine(ProjectionAt::Built);
        assert_eq!(later.kept, Kept::Calculator);
        assert!(later.announcement().starts_with("building the electroweak engine of this calculator, once per calculator"));
        assert!(electroweak_engine(ProjectionAt::Cached).announcement().contains("read from the evaluator cache, once per "));
        // a transport kernel is the process's: every calculator uses the one that was made
        // first. A construction keeps its exact data where compiled evaluators stay, and a
        // later process reads them, once per process
        let kernel = transport_kernel(2, 1, false);
        assert_eq!(kernel.kept, compiled_kept());
        let built = kernel.kept.once();
        assert_eq!(kernel.announcement().split(" (").next(), Some(format!("building the two-loop transport kernel on 1 thread, {built}").as_str()));
        assert!(kernel.measured.is_some() && !kernel.announcement().contains("calculator"));
        assert_eq!(transport_kernel(1, 8, false).announcement(), format!("building the one-loop transport kernel on 8 threads, {built}"));
        assert_eq!(transport_kernel(1, 8, false).done, "built the one-loop transport kernel on 8 threads");
        let once = Kept::Process.once();
        assert_eq!(once, if WEBASSEMBLY { "once per visit of the page" } else { "once per process" });
        let read = transport_kernel(2, 8, true);
        assert_eq!((read.kind, read.loops, read.kept, read.measured), (SetupKind::TransportKernel, 2, Kept::Process, None));
        assert_eq!(read.announcement(), format!("reading the two-loop transport kernel from the evaluator cache, {once}"));
        assert_eq!(read.done, "read the two-loop transport kernel from the evaluator cache");
        // so are the differential equations of the general route, one set for each way the mass
        // ratio enters, which the sentence and the subject name
        let route = general_route(2, RouteMass::Grid(Mass::Top));
        assert!(route.announcement().starts_with(&format!("preparing the two-loop differential equations for the general route at the top mass, {once}")));
        assert!(route.kind == SetupKind::GeneralRoute && route.kept == Kept::Process && route.subject == "top mass");
        let bottom = general_route(2, RouteMass::Grid(Mass::Bottom));
        assert_eq!((bottom.subject.as_str(), bottom.kept), ("bottom mass", Kept::Process));
        assert_eq!(bottom.done, "prepared the two-loop differential equations for the general route at the bottom mass");
        let any = general_route(1, RouteMass::Coordinate);
        assert_eq!(any.announcement(), format!("preparing the one-loop differential equations for the general route with the mass ratio as a coordinate, {once}"));
        assert_eq!((any.subject.as_str(), any.kept), ("any mass", Kept::Process));
        // but at a mass ratio that is not the grid's: those stay with their calculator
        let own = general_route(1, RouteMass::Other);
        assert_eq!(
            own.announcement(),
            "preparing the one-loop differential equations of this calculator for the general route at a mass ratio of its own, once per calculator"
        );
        assert_eq!((own.subject.as_str(), own.kept), ("another mass", Kept::Calculator));
        assert!(RouteMass::Coordinate.shared() && RouteMass::Grid(Mass::Top).shared() && !RouteMass::Other.shared());
    }
}
