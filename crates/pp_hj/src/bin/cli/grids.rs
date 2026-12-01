// `pp_hj grids`: install, check and share the grid (included by pp_hj.rs; not a binary of
// its own).

use std::io::IsTerminal;

use pp_hj::grids::{self, FetchOptions, GridStatus, InstallOptions, InstallReport, PackOptions, PackReport, VerifyReport, human_bytes};
use pp_hj::progress::Monitor;

/// The grid: install the official package, check it, pack the current (grown) grid to
/// share it, install a shared one
#[derive(Subcommand)]
enum GridsCommand {
    /// Download the official grid (pp_hj-grids-v1.tar.zst, 1.64 GB; 3.9 GB installed),
    /// check it and install it into $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids,
    /// where every later run finds it. An interrupted download resumes
    Fetch {
        /// The grid directory [default: $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids]
        #[arg(long, value_name = "DIR")]
        dir: Option<PathBuf>,
        /// Use this copy of the official archive instead of downloading it (checked the
        /// same way; never deleted)
        #[arg(long, value_name = "FILE", conflicts_with = "url")]
        from: Option<PathBuf>,
        /// Download from this URL (a mirror) instead of the release
        #[arg(long)]
        url: Option<String>,
        /// Keep the downloaded archive (in DIR/.pp_hj-grids/download/)
        #[arg(long)]
        keep: bool,
        /// Install again even when the official grid is installed
        #[arg(long)]
        force: bool,
        /// Print the report as JSON
        #[arg(long)]
        json: bool,
    },
    /// Install a grid archive downloaded by hand or shared with you: the official package
    /// or a full grid packed by pp_hj replaces the base grid, an overlay (grown records) is
    /// merged into the grown layer
    Install {
        /// The archive (.tar.zst), a path or an http(s) URL
        archive: String,
        /// The archive's SHA-256, checked before anything is extracted
        #[arg(long, value_name = "HEX")]
        sha256: Option<String>,
        /// The grid directory [default: $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids]
        #[arg(long, value_name = "DIR")]
        dir: Option<PathBuf>,
        /// Keep an archive downloaded from a URL
        #[arg(long)]
        keep: bool,
        /// Print the report as JSON
        #[arg(long)]
        json: bool,
    },
    /// What grid is installed where: its identity, the records per bank (base and grown),
    /// the disk use, and quick checks
    Status {
        /// The grid directory [default: $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids]
        #[arg(long, value_name = "DIR")]
        dir: Option<PathBuf>,
        /// Print the status as JSON
        #[arg(long)]
        json: bool,
    },
    /// Check the SHA-256 of every file of the grid, and with --deep decode every record
    Verify {
        /// The grid directory [default: $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids]
        #[arg(long, value_name = "DIR")]
        dir: Option<PathBuf>,
        /// Also decode every record and check its accuracy claim (minutes)
        #[arg(long)]
        deep: bool,
        /// Print the report as JSON
        #[arg(long)]
        json: bool,
    },
    /// Pack the current grid into a deterministic, shareable archive: the full grid with
    /// the grown records merged in (default), or only the grown records (--grown-only, an
    /// overlay for a grid with the same base). Prints its size, SHA-256 and the command
    /// the recipient runs
    Pack {
        /// The archive to write, NAME.tar.zst (NAME is also its top directory)
        #[arg(long, short, value_name = "FILE")]
        output: PathBuf,
        /// Pack only the grown records (an overlay)
        #[arg(long)]
        grown_only: bool,
        /// A description for the manifest and README
        #[arg(long, value_name = "TEXT")]
        description: Option<String>,
        /// Who packs it, as it should be shown (nothing by default)
        #[arg(long, value_name = "TEXT")]
        author: Option<String>,
        /// The grid directory [default: $PP_HJ_CACHE_DIR, else ~/.local/share/pp_hj/grids]
        #[arg(long, value_name = "DIR")]
        dir: Option<PathBuf>,
        /// The grown layer to pack [default: the grid's grown/; the --grown-dir of runs that
        /// grew a grid they could not write to]
        #[arg(long, value_name = "DIR")]
        grown_dir: Option<PathBuf>,
        /// zstd level [default: 12]
        #[arg(long)]
        level: Option<i32>,
        /// zstd threads [default: the cores, at most 16; the bytes do not depend on it]
        #[arg(long, value_name = "N")]
        zstd_threads: Option<u32>,
        /// Print the report as JSON
        #[arg(long)]
        json: bool,
    },
}

/// The flag that Ctrl-C (SIGINT) raises: the first one cancels the running work cleanly, a
/// second one ends the program at once (status 130).
fn interrupt_flag() -> &'static std::sync::Arc<std::sync::atomic::AtomicBool> {
    static FLAG: std::sync::OnceLock<std::sync::Arc<std::sync::atomic::AtomicBool>> = std::sync::OnceLock::new();
    FLAG.get_or_init(|| {
        let flag = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
        let _ = signal_hook::flag::register_conditional_shutdown(signal_hook::consts::SIGINT, 130, flag.clone());
        let _ = signal_hook::flag::register(signal_hook::consts::SIGINT, flag.clone());
        flag
    })
}

/// Run `work` under `monitor` on this thread, cancelling it when Ctrl-C is pressed.
fn interruptible<T: Send>(monitor: &Monitor, work: impl FnOnce() -> pp_hj::Result<T> + Send) -> pp_hj::Result<T> {
    let flag = interrupt_flag().clone();
    let done = std::sync::atomic::AtomicBool::new(false);
    std::thread::scope(|scope| {
        let watcher = monitor.clone();
        let done = &done;
        scope.spawn(move || {
            while !done.load(std::sync::atomic::Ordering::SeqCst) {
                if flag.load(std::sync::atomic::Ordering::SeqCst) {
                    watcher.cancel();
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(100));
            }
        });
        let result = monitor.run(work);
        done.store(true, std::sync::atomic::Ordering::SeqCst);
        result
    })
}

/// Run `work` under a monitor, interruptible with Ctrl-C; on a terminal, a progress line on
/// standard error.
fn with_progress<T: Send>(work: impl FnOnce() -> pp_hj::Result<T> + Send) -> pp_hj::Result<T> {
    let monitor = Monitor::new();
    if !std::io::stderr().is_terminal() {
        return interrupted(interruptible(&monitor, work));
    }
    let watcher = monitor.clone();
    let done = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
    let finished = done.clone();
    let printer = std::thread::spawn(move || {
        let mut shown = false;
        while !finished.load(std::sync::atomic::Ordering::SeqCst) {
            std::thread::sleep(std::time::Duration::from_millis(500));
            let now = watcher.snapshot();
            if now.elapsed < 1.0 {
                continue;
            }
            let mut line = now.detail.clone();
            if now.bytes_total > 0 {
                line.push_str(&format!(
                    " · {} of {} ({:.0}%)",
                    human_bytes(now.bytes_done),
                    human_bytes(now.bytes_total),
                    100.0 * now.fraction().unwrap_or(0.0)
                ));
            }
            line.push_str(&format!(" · {:.0} s", now.elapsed));
            let width = 110;
            let line: String = line.chars().take(width).collect();
            eprint!("\r{line:<width$}");
            shown = true;
        }
        if shown {
            eprint!("\r{:<110}\r", "");
        }
    });
    let result = interruptible(&monitor, work);
    done.store(true, std::sync::atomic::Ordering::SeqCst);
    let _ = printer.join();
    interrupted(result)
}

/// A run that Ctrl-C cancelled ends the program with status 130 (what it left behind:
/// nothing, or a partial download the next call resumes).
fn interrupted<T>(result: pp_hj::Result<T>) -> pp_hj::Result<T> {
    if let Err(Error::Cancelled(_)) = &result {
        eprintln!("pp_hj: interrupted");
        std::process::exit(130);
    }
    result
}

fn json_text<T: serde::Serialize>(value: &T) -> Outcome<String> {
    serde_json::to_string_pretty(value).map(|t| t + "\n").map_err(|e| Failure(e.to_string()))
}

fn install_text(report: &InstallReport) -> String {
    let mut text = String::new();
    let what = match report.kind.as_str() {
        "official" => format!("the official grid {}", report.name),
        "full" => format!("the full grid {}", report.name),
        _ => format!("the overlay {}", report.name),
    };
    match report.action.as_str() {
        "present" => text.push_str(&format!(
            "{what} is installed in {} already (`pp_hj grids verify` checks it; --force installs it again)\n",
            report.directory.display()
        )),
        "merged" => text.push_str(&format!(
            "merged {what} into the grown layer of {}\n",
            report.directory.display()
        )),
        _ => text.push_str(&format!("installed {what} into {}\n", report.directory.display())),
    }
    if let Some(archive) = &report.archive {
        text.push_str(&format!(
            "  archive: {} ({}, SHA-256 {}){}\n",
            archive.path.display(),
            human_bytes(archive.bytes),
            archive.sha256,
            if archive.deleted { ", deleted" } else { "" }
        ));
    }
    if let Some(base) = &report.base {
        text.push_str(&format!(
            "  base: {}{} (digest {})\n",
            base.name,
            if base.official { ", the official grid" } else { "" },
            base.digest.chars().take(16).collect::<String>()
        ));
    }
    if let Some(made) = &report.made_with {
        text.push_str(&format!(
            "  made with pp_hj {} (commit {}){}\n",
            made.pp_hj,
            made.commit,
            report.author.as_ref().map(|a| format!(" by {a}")).unwrap_or_default()
        ));
    }
    if let Some(description) = &report.description {
        text.push_str(&format!("  description: {description}\n"));
    }
    for bank in &report.banks {
        let added = if report.kind == "official" { String::new() } else { format!(" (+{} added)", bank.added) };
        text.push_str(&format!("  {:<36} {:>9} records{added}\n", bank.path, bank.records));
    }
    for note in &report.notes {
        text.push_str(&format!("  note: {note}\n"));
    }
    if report.action != "present" {
        let seconds: f64 = report.seconds.values().sum();
        text.push_str(&format!("  {seconds:.0} s\n"));
    }
    if grids::default_dir().ok().as_deref() == Some(report.directory.as_path()) {
        text.push_str("  every later run finds it there\n");
    } else {
        text.push_str(&format!(
            "  pp_hj finds it with: export PP_HJ_CACHE_DIR={}\n",
            report.directory.display()
        ));
    }
    text
}

fn status_text(status: &GridStatus) -> String {
    let mut text = format!("grid directory: {} ({})\n", status.directory.display(), status.origin);
    let identity = match status.kind.as_str() {
        "official" => format!("the official grid {} (release {})", grids::OFFICIAL.name, grids::OFFICIAL.release),
        "enhanced" => {
            let m = status.manifest.as_ref();
            format!(
                "the enhanced grid {} (base {}, {} records added{})",
                status.name.clone().unwrap_or_default(),
                m.map(|m| m.base.name.clone()).unwrap_or_default(),
                m.map(|m| m.grown.records).unwrap_or(0),
                m.and_then(|m| m.author.clone()).map(|a| format!(", packed by {a}")).unwrap_or_default()
            )
        }
        "incomplete" => "an interrupted installation".into(),
        "unidentified" => "files without a known identity (not the official grid, no PP_HJ_GRID.json)".into(),
        _ => "no grid".into(),
    };
    text.push_str(&format!("installed: {identity}\n"));
    for bank in &status.banks {
        let family = match &bank.mass {
            Some(mass) => format!("{} {mass}", bank.family),
            None => bank.family.clone(),
        };
        text.push_str(&format!(
            "  {:<5} {:<36} {:<14} {:>9} records {:>10}\n",
            bank.layer,
            bank.path,
            family,
            bank.records,
            human_bytes(bank.bytes)
        ));
    }
    text.push_str(&format!(
        "records: {} in the base grid, {} grown ({}); disk {}\n",
        status.base_records,
        status.grown_records,
        status.grown_directory.display(),
        human_bytes(status.disk_bytes)
    ));
    if status.ok {
        text.push_str("checks: ok (every file present with its size, every bank opens; `pp_hj grids verify` checks the SHA-256)\n");
    } else {
        for problem in &status.problems {
            text.push_str(&format!("problem: {problem}\n"));
        }
    }
    if let Some(hint) = &status.hint {
        text.push_str(&format!("install it with: {hint}\n"));
    }
    text
}

fn verify_text(report: &VerifyReport) -> String {
    let mut text = format!("grid directory: {} ({})\n", report.directory.display(), report.kind);
    for (path, result) in &report.files {
        let decoded = report.decoded.get(path).map(|n| format!(", {n} records decoded")).unwrap_or_default();
        text.push_str(&format!("  {path}: {result}{decoded}\n"));
    }
    for (path, n) in &report.decoded {
        if !report.files.contains_key(path) {
            text.push_str(&format!("  {path}: {n} records decoded\n"));
        }
    }
    for problem in &report.problems {
        text.push_str(&format!("problem: {problem}\n"));
    }
    text.push_str(&format!("{} ({:.0} s)\n", if report.ok { "ok" } else { "FAILED" }, report.seconds));
    text
}

fn pack_text(report: &PackReport) -> String {
    let mut text = format!(
        "wrote {} ({}: {})\n  size {}, SHA-256 {}\n  base: {}{}\n",
        report.output.display(),
        if report.kind == "full" { "a full grid" } else { "an overlay of grown records" },
        report.name,
        human_bytes(report.bytes),
        report.sha256,
        report.manifest.base.name,
        if report.manifest.base.official { " (the official grid)" } else { "" }
    );
    for bank in &report.manifest.banks {
        text.push_str(&format!("  {:<36} {:>9} records (+{} added)\n", bank.path, bank.records, bank.added));
    }
    text.push_str(&format!(
        "  {:.0} s\nshare it; the recipient runs:\n  {}\n",
        report.seconds, report.install_command
    ));
    text
}

fn grids_command(command: &GridsCommand) -> Outcome<()> {
    match command {
        GridsCommand::Fetch { dir, from, url, keep, force, json } => {
            let options = FetchOptions {
                directory: dir.clone(),
                from: from.clone(),
                url: url.clone(),
                keep: *keep,
                force: *force,
            };
            let report = with_progress(|| grids::fetch(&options))?;
            emit(&if *json { json_text(&report)? } else { install_text(&report) })
        }
        GridsCommand::Install { archive, sha256, dir, keep, json } => {
            let options = InstallOptions { directory: dir.clone(), sha256: sha256.clone(), keep: *keep };
            let report = with_progress(|| grids::install(archive, &options))?;
            emit(&if *json { json_text(&report)? } else { install_text(&report) })
        }
        GridsCommand::Status { dir, json } => {
            let status = grids::status(dir.as_deref())?;
            emit(&if *json { json_text(&status)? } else { status_text(&status) })
        }
        GridsCommand::Verify { dir, deep, json } => {
            let report = with_progress(|| grids::verify(dir.as_deref(), *deep))?;
            let ok = report.ok;
            emit(&if *json { json_text(&report)? } else { verify_text(&report) })?;
            if ok { Ok(()) } else { fail("the grid does not check out") }
        }
        GridsCommand::Pack { output, grown_only, description, author, dir, grown_dir, level, zstd_threads, json } => {
            let options = PackOptions {
                directory: dir.clone(),
                grown: grown_dir.clone(),
                output: output.clone(),
                grown_only: *grown_only,
                description: description.clone(),
                author: author.clone(),
                level: *level,
                threads: *zstd_threads,
            };
            let report = with_progress(|| grids::pack(&options))?;
            emit(&if *json { json_text(&report)? } else { pack_text(&report) })
        }
    }
}
