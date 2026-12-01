//! Records the git commit pp_hj is built from (`PP_HJ_GIT_COMMIT`, `unknown` outside a git
//! checkout), which the manifests of packed grids name (`pp_hj::grids::MadeWith`). A value
//! set in the environment is used as it is.

use std::path::Path;
use std::process::Command;

fn git(arguments: &[&str]) -> Option<String> {
    let manifest = std::env::var("CARGO_MANIFEST_DIR").ok()?;
    let output = Command::new("git").args(arguments).current_dir(&manifest).output().ok()?;
    output.status.success().then(|| String::from_utf8_lossy(&output.stdout).trim().to_owned())
}

fn main() {
    println!("cargo:rerun-if-env-changed=PP_HJ_GIT_COMMIT");
    println!("cargo:rerun-if-changed=build.rs");
    let manifest = std::env::var("CARGO_MANIFEST_DIR").unwrap_or_default();
    // rebuild when HEAD moves: the HEAD file, the branch it names, the packed refs, and the
    // checkout's reflog (written on every commit, checkout and reset, also when the branch's
    // ref is packed and has no file of its own)
    let mut watched = vec!["HEAD".to_owned(), "packed-refs".to_owned(), "logs/HEAD".to_owned()];
    if let Some(branch) = git(&["symbolic-ref", "-q", "HEAD"]) {
        watched.push(branch);
    }
    for name in watched {
        if let Some(path) = git(&["rev-parse", "--git-path", &name]) {
            let path = Path::new(&manifest).join(path);
            if path.exists() {
                println!("cargo:rerun-if-changed={}", path.display());
            }
        }
    }
    let commit = std::env::var("PP_HJ_GIT_COMMIT")
        .ok()
        .filter(|c| !c.is_empty())
        .or_else(|| git(&["rev-parse", "--short=12", "HEAD"]))
        .unwrap_or_else(|| "unknown".to_owned());
    println!("cargo:rustc-env=PP_HJ_GIT_COMMIT={commit}");
}
