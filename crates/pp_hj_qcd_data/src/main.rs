//! `pp_hj_qcd_data`: build-time generator of the QCD amplitude data of pp_hj.
//!
//! It reads the plain-text files of the old linlo plugin (rule maps, bases, root flips)
//! and the plain-text export of its amplitude files (Symbolica syntax), and writes the
//! compact data files under `data/qcd/` that pp_hj embeds. pp_hj itself never runs it;
//! it needs no Mathematica.
//!
//! ```text
//! pp_hj_qcd_data masters    <Dependencies/Dependencies dir> <out.json>
//! pp_hj_qcd_data amplitude  <export/amplitudes dir> <set> <loops> <out.json.gz>
//! pp_hj_qcd_data integrals  <in.m> <out.json>           (DiffExp vector of the old cache)
//! ```

mod amplitudes;
mod integrals;
mod masters;
mod mma;

use std::io::Write;
use std::path::PathBuf;

/// Write `value` as JSON, gzip-compressed for a `.gz` path. The gzip stream is
/// deterministic (no file name, modification time 0, operating system "unknown",
/// compression level 9), so regenerating a data file reproduces the committed bytes.
fn write_json<T: serde::Serialize>(value: &T, out: &PathBuf) -> Result<(), String> {
    let text = serde_json::to_string(value).map_err(|e| e.to_string())?;
    if out.extension().is_some_and(|e| e == "gz") {
        let file = std::fs::File::create(out).map_err(|e| e.to_string())?;
        let mut gz = flate2::GzBuilder::new()
            .mtime(0)
            .operating_system(255)
            .write(file, flate2::Compression::best());
        gz.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
        gz.finish().map_err(|e| e.to_string())?;
    } else {
        std::fs::write(out, text).map_err(|e| e.to_string())?;
    }
    Ok(())
}

fn run() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    let usage = "usage: pp_hj_qcd_data masters <dir> <out> | amplitude <dir> <set> <loops> <out> | integrals <in.m> <out>";
    match args.get(1).map(String::as_str) {
        Some("masters") if args.len() == 4 => {
            let record = masters::generate(&PathBuf::from(&args[2]))?;
            write_json(&record, &PathBuf::from(&args[3]))
        }
        Some("amplitude") if args.len() == 6 => {
            let loops: u8 = args[4].parse().map_err(|_| "loops must be 1 or 2")?;
            let record = amplitudes::generate(&PathBuf::from(&args[2]), &args[3], loops)?;
            write_json(&record, &PathBuf::from(&args[5]))
        }
        Some("simplify-sample") if args.len() == 6 => {
            let loops: u8 = args[4].parse().map_err(|_| "loops")?;
            let n: usize = args[5].parse().map_err(|_| "count")?;
            amplitudes::simplify_sample(&PathBuf::from(&args[2]), &args[3], loops, n)
        }
        Some("check-qqhg3") if args.len() == 4 => {
            let loops: u8 = args[3].parse().map_err(|_| "loops must be 1 or 2")?;
            let report = amplitudes::check_qqhg3(&PathBuf::from(&args[2]), loops)?;
            for line in &report {
                println!("{line}");
            }
            println!("{} differing coefficients", report.len());
            Ok(())
        }
        Some("formfactors") if args.len() == 4 => {
            let record = integrals::convert_formfactors(&PathBuf::from(&args[2]))?;
            write_json(&record, &PathBuf::from(&args[3]))
        }
        Some("processed") if args.len() == 4 => {
            let record = integrals::convert_processed(&PathBuf::from(&args[2]))?;
            write_json(&record, &PathBuf::from(&args[3]))
        }
        Some("integrals") if args.len() == 4 => {
            let record = integrals::convert(&PathBuf::from(&args[2]))?;
            write_json(&record, &PathBuf::from(&args[3]))
        }
        _ => Err(usage.into()),
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
