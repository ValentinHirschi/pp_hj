#!/usr/bin/env bash
# Build the Pyodide (WebAssembly) wheel of pp_hj: pp_hj-<version>-cp310-abi3-pyemscripten_2026_0_wasm32.whl
#
#   scripts/wasm/build_wheel.sh [OUTDIR]         (default OUTDIR: dist)
#
# `just wasm-wheel` runs it after installing the tools it needs. On the PATH: pyodide
# (pyodide-build 0.39.0) and maturin from a Python 3.14 environment, rustup with a toolchain
# >= 1.96 that has the target wasm32-unknown-emscripten (RUSTUP_TOOLCHAIN, default 1.98.0), GNU
# make, and a C compiler and ar for the host. The Emscripten SDK and Pyodide's headers come
# from `pyodide xbuildenv install 314.0.7`.
#
# The module is built from the same workspace and lock file as the native build, with the
# feature `wasm` of crates/pp_hj_py (Symbolica's pure-Rust arithmetic, the shipped QCD nodes
# inside the library, no grid archives and no command-line tools) and the cargo profile
# `wasm-release` of the root Cargo.toml.
#
# Settings (environment):
#   WASM_ROUTE           pyodide (pyodide-build drives maturin, the default), or maturin: maturin
#                        alone, for a toolchain that is already complete (nix, an activated
#                        emsdk): cargo and rustc with the emscripten std, emcc, wasm-opt and
#                        python3.14 on the PATH, PYO3_CROSS_LIB_DIR naming the directory of
#                        Pyodide's _sysconfigdata__emscripten_wasm32-emscripten.py
#   WASM_FEATURES        cargo features of crates/pp_hj_py                               [wasm]
#   WASM_PROFILE         cargo profile                                                   [wasm-release]
#   WASM_OPT_LEVEL       level of the Binaryen pass after the link, -O0 .. -Oz, or `default`
#                        for Emscripten's own (-O3: 7% less installed size, the same download
#                        and speed, minutes more of build)                               [-O0]
#   WASM_OPT_DEDUPLICATE 1: with a forced level, also merge identical functions          [1]
#   WASM_ZSTD            1: recompress the wheel with Zstandard level 22 for hosting and
#                        keep the Deflate wheel (the form PyPI accepts) in OUTDIR/pypi    [1]
#   WASM_FETCH           1: `cargo fetch --locked` first (RustFlow's build script reads the
#                        dependency graph offline)                                       [1]
#   WASM_KEEP_PATHS      1: do not fail when the wheel contains directories of this
#                        machine (they are remapped at compile time, replaced in the
#                        wheel's metadata, and checked for)                              [0]
#   CARGO_BUILD_JOBS     compiler processes (at 16 the largest one reached 4-6 GB); also
#                        bounds Binaryen's threads
# CARGO_TARGET_DIR is honoured; nothing else of cargo's configuration is changed.
set -euo pipefail

outdir="${1:-dist}"
route="${WASM_ROUTE:-pyodide}"
features="${WASM_FEATURES:-wasm}"
profile="${WASM_PROFILE:-wasm-release}"
wasm_opt_level="${WASM_OPT_LEVEL:--O0}"
wasm_deduplicate="${WASM_OPT_DEDUPLICATE:-1}"
zstd="${WASM_ZSTD:-1}"
platform_version="${PYEMSCRIPTEN_PLATFORM_VERSION:-2026_0}"

case "$route" in pyodide|maturin) ;; *) echo "WASM_ROUTE must be pyodide or maturin, not '$route'" >&2; exit 2 ;; esac
case "$wasm_opt_level" in default|-O0|-O1|-O2|-O3|-O4|-Os|-Oz) ;; *) echo "invalid WASM_OPT_LEVEL '$wasm_opt_level'" >&2; exit 2 ;; esac
case "$wasm_deduplicate" in 0|1) ;; *) echo "WASM_OPT_DEDUPLICATE must be 0 or 1" >&2; exit 2 ;; esac

root="$(cd "$(dirname "$0")/../.." && pwd)"
if [ ! -f "$root/crates/pp_hj_py/pyproject.toml" ]; then
    echo "no pp_hj checkout at $root" >&2
    exit 2
fi
case "$outdir" in /*) ;; *) outdir="$PWD/$outdir" ;; esac
mkdir -p "$outdir"
outdir="$(cd "$outdir" && pwd)"
started=$(date +%s)

need() { command -v "$1" >/dev/null 2>&1 || { echo "missing on the PATH: $1 ($2)" >&2; exit 2; }; }
need maturin "pip install maturin==1.15.0"
need python3 "Python 3.14 of the build environment"
if [ "$route" = pyodide ]; then
    need pyodide "pip install pyodide-build==0.39.0 in a Python 3.14 environment, then pyodide xbuildenv install 314.0.7"
    need rustup "https://rustup.rs"
    need make "GNU make: pyodide-build reads its settings through it"
    need cc "a C compiler for the host: build scripts run there"
    need ar "an archiver for the host"
    # Pyodide's own default toolchain (1.93) is older than pp_hj's minimum (1.96)
    export RUSTUP_TOOLCHAIN="${RUSTUP_TOOLCHAIN:-1.98.0}"
    if ! rustup target list --toolchain "$RUSTUP_TOOLCHAIN" --installed 2>/dev/null | grep -qx wasm32-unknown-emscripten; then
        echo "the toolchain $RUSTUP_TOOLCHAIN lacks the target: rustup toolchain install $RUSTUP_TOOLCHAIN --profile minimal --target wasm32-unknown-emscripten" >&2
        exit 2
    fi
    # cargo and rustc of that toolchain, whatever other cargo comes first on the PATH (a
    # distribution's, nix's): that one would ignore RUSTUP_TOOLCHAIN and lack the target
    PATH="$(dirname "$(rustup which --toolchain "$RUSTUP_TOOLCHAIN" cargo)"):$PATH"
    export PATH
    binaryen_bin="$(pyodide config get emsdk_dir)/upstream/bin"
    if [ ! -x "$binaryen_bin/wasm-opt" ]; then
        pyodide xbuildenv install-emscripten
    fi
else
    need emcc "the Emscripten SDK of the Pyodide release (5.0.3 for Pyodide 314)"
    need wasm-opt "Binaryen, part of the Emscripten SDK"
    if [ -z "${PYO3_CROSS_LIB_DIR:-}" ]; then
        echo "set PYO3_CROSS_LIB_DIR to the directory of Pyodide's _sysconfigdata__emscripten_wasm32-emscripten.py" >&2
        exit 2
    fi
    binaryen_bin="$(dirname "$(command -v wasm-opt)")"
fi

scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT

# Binaryen starts one thread per core unless told otherwise
if [ -n "${CARGO_BUILD_JOBS:-}" ]; then
    export BINARYEN_CORES="${BINARYEN_CORES:-$CARGO_BUILD_JOBS}"
fi
if [ "$wasm_opt_level" != default ]; then
    # Force the level of the Binaryen pass that Emscripten runs on the linked module. A private
    # BINARYEN_ROOT whose wasm-opt rewrites that one call; the SDK itself is not touched.
    tools="$scratch/binaryen"
    mkdir -p "$tools/bin"
    for binary in "$binaryen_bin"/*; do
        [ "${binary##*/}" = wasm-opt ] || ln -s "$binary" "$tools/bin/${binary##*/}"
    done
    cat > "$tools/bin/wasm-opt" <<'WRAPPER'
#!/usr/bin/env bash
post=0
for argument in "$@"; do [ "$argument" = --post-emscripten ] && post=1; done
if [ "$post" = 0 ]; then exec "$REAL_WASM_OPT" "$@"; fi
arguments=()
for argument in "$@"; do
    case "$argument" in
        -O0|-O1|-O2|-O3|-O4|-Os|-Oz) arguments+=("$WASM_OPT_FORCE_LEVEL") ;;
        *) arguments+=("$argument") ;;
    esac
done
if [ "$WASM_OPT_FORCE_DEDUPLICATE" = 1 ]; then arguments+=(--duplicate-function-elimination); fi
{ echo "called: wasm-opt $*"; echo "run:    wasm-opt ${arguments[*]}"; } >> "$WASM_OPT_LOG"
exec "$REAL_WASM_OPT" "${arguments[@]}"
WRAPPER
    chmod +x "$tools/bin/wasm-opt"
    export EM_BINARYEN_ROOT="$tools"
    export REAL_WASM_OPT="$binaryen_bin/wasm-opt"
    export WASM_OPT_FORCE_LEVEL="$wasm_opt_level" WASM_OPT_FORCE_DEDUPLICATE="$wasm_deduplicate"
    export WASM_OPT_LOG="$scratch/wasm-opt.log"
    : > "$WASM_OPT_LOG"
fi

# RustFlow's build script fingerprints the dependency graph of the workspace with these features and
# refuses a graph whose RustFlow features differ from the build's (its docs/dependency-embedding.md).
export RUSTFLOW_WORKSPACE_MANIFEST="$root/Cargo.toml"
export RUSTFLOW_WORKSPACE_FEATURES="pp_hj_py/${features//,/,pp_hj_py/}"
export RUSTFLOW_WORKSPACE_NO_DEFAULT_FEATURES=1
# Build scripts and proc macros run on the host and keep its compiler; C compiled for the target
# must be position independent to go into the side module.
export HOST_CC="${HOST_CC:-$(command -v cc)}" HOST_AR="${HOST_AR:-$(command -v ar)}"
export CFLAGS_wasm32_unknown_emscripten="${CFLAGS_wasm32_unknown_emscripten:--fPIC}"

cd "$root"
if [ "${WASM_FETCH:-1}" = 1 ]; then
    cargo fetch --locked
fi

# The module goes onto public pages: the directories of this machine that the compiler would
# write into it (panic locations of every crate) are replaced by neutral names. The flags are
# for the target only; build scripts and proc macros run on the host without them.
cargo metadata --locked --offline --format-version 1 > "$scratch/metadata.json"
remap="$(python3 "$root/scripts/wasm/remap_paths.py" "$root" < "$scratch/metadata.json")"
# The wheel will hold Symbolica, compiled: it must carry Symbolica's licence, the file of the
# very source cargo resolved. Found before anything is compiled; without it there is no wheel.
symbolica_licence="$(python3 "$root/scripts/wasm/symbolica_licence.py" locate < "$scratch/metadata.json")"
# One flag per argument in CARGO_ENCODED_RUSTFLAGS, whose separator is the unit separator (0x1f):
# a directory with a space in its name stays one argument, which RUSTFLAGS (split at spaces)
# cannot do. Cargo reads the encoded variable first; flags the caller set come before ours.
separator=$'\x1f'
flags="${CARGO_ENCODED_RUSTFLAGS:-}"
if [ -z "$flags" ]; then
    for flag in ${RUSTFLAGS:-}; do flags="${flags:+$flags$separator}$flag"; done
fi
flags="${flags:+$flags$separator}-C${separator}link-arg=-sSIDE_MODULE=2"
while IFS= read -r flag; do
    flags="$flags$separator$flag"
done < <(printf '%s\n' "$remap" | sed -n 's/^flag //p')
export CARGO_ENCODED_RUSTFLAGS="$flags"
unset RUSTFLAGS

# Only the module's entry point is exported; -Bsymbolic binds its own symbols locally.
link_args="-C link-arg=-sEXPORTED_FUNCTIONS=_PyInit__pp_hj -C link-arg=-Wl,-Bsymbolic -C link-arg=-O3"
build_args="--locked --profile $profile --no-default-features --features $features"

build="$scratch/wheel"
mkdir "$build"
if [ "$route" = pyodide ]; then
    pyodide build crates/pp_hj_py --outdir "$build" --no-isolation \
        -C "maturin.build-args=$build_args -- $link_args"
else
    export PYO3_CROSS=1 PYO3_CROSS_PYTHON_VERSION="${PYO3_CROSS_PYTHON_VERSION:-3.14}"
    export MATURIN_PYEMSCRIPTEN_PLATFORM_VERSION="$platform_version"
    # shellcheck disable=SC2086
    maturin build $build_args --manifest-path crates/pp_hj_py/Cargo.toml \
        --target wasm32-unknown-emscripten -i "python$PYO3_CROSS_PYTHON_VERSION" --out "$build" -- $link_args
fi

built="$(ls "$build"/pp_hj-*-pyemscripten_"${platform_version}"_wasm32.whl)"
# maturin's bill of materials in the wheel's metadata names the local crates by their
# directories: the same neutral names there.
printf '%s\n' "$remap" | sed -n 's/^map //p' > "$scratch/map.txt"
python3 "$root/scripts/wasm/sanitize_wheel.py" "$built" "$scratch/map.txt"
# Symbolica's licence next to pp_hj's own, byte for byte (after the step above, which rewrites text files).
python3 "$root/scripts/wasm/symbolica_licence.py" add "$built" "$symbolica_licence"
# What must not be in a wheel for a public page: files of a developer checkout (a native
# module left by `maturin develop`, byte code) and the directories of this machine. And what
# must be in it: the two licences.
printf '%s\n' "$remap" | sed -n 's/^path //p' > "$scratch/paths.txt"
python3 "$root/scripts/wasm/check_wheel.py" "$built" "$scratch/paths.txt" "${WASM_KEEP_PATHS:-0}" "$symbolica_licence"

rm -f "$outdir"/pp_hj-*-pyemscripten_*_wasm32.whl "$outdir"/pypi/pp_hj-*-pyemscripten_*_wasm32.whl
wheel="$outdir/$(basename "$built")"
if [ "$zstd" = 1 ]; then
    # PyPI takes stored and Deflate entries only; the Zstandard copy is the one to host for micropip
    # (Pyodide 314 = Python 3.14 reads it). File contents and RECORD are unchanged.
    mkdir -p "$outdir/pypi"
    cp "$built" "$outdir/pypi/"
    python3 "$root/scripts/wasm/zstd_wheel.py" "$built" "$wheel"
else
    cp "$built" "$wheel"
fi
if [ -f "${WASM_OPT_LOG:-/nonexistent}" ]; then
    cp "$WASM_OPT_LOG" "$outdir/wasm-opt.log"
fi
# the line `sha256sum` writes and `sha256sum -c` reads, without needing that tool here
python3 - "$wheel" > "$wheel.sha256" <<'SHA256'
import hashlib, pathlib, sys
wheel = pathlib.Path(sys.argv[1])
print(f"{hashlib.sha256(wheel.read_bytes()).hexdigest()}  {wheel.name}")
SHA256
ls -l "$wheel"
echo "wheel: $wheel"
echo "sha256: $(cut -d' ' -f1 "$wheel.sha256")"
echo "built in $(( $(date +%s) - started )) s"
