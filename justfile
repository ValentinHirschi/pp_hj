# Tasks of a pp_hj checkout (https://github.com/casey/just): `just --list` shows them.
# The Python environment is the active virtual environment, else `.venv` in this checkout;
# its `bin/` comes first on the PATH of every recipe.

set positional-arguments

venv := env_var_or_default("VIRTUAL_ENV", justfile_directory() / ".venv")
python := venv / "bin" / "python"

export PATH := venv / "bin" + ":" + env_var("PATH")

# List the recipes
default:
    @just --list

# Build pp_hj, pp_hj_cache and the Python module into the environment (the active one, else .venv)
dev-install:
    #!/usr/bin/env bash
    set -euo pipefail
    if [ ! -x "{{ python }}" ]; then
        echo "creating the virtual environment {{ venv }}"
        python3 -m venv "{{ venv }}"
    fi
    cargo build --release -p pp_hj --bin pp_hj --bin pp_hj_cache
    # the target directory as cargo sees it ($CARGO_TARGET_DIR, a configured one, or ./target)
    target=$(cargo metadata --format-version 1 --no-deps | "{{ python }}" -c 'import json, sys; print(json.load(sys.stdin)["target_directory"])')
    "{{ python }}" -m pip install --quiet "maturin>=1.9,<2" "numpy>=1.21"
    (cd crates/pp_hj_py && VIRTUAL_ENV="{{ venv }}" "{{ venv }}/bin/maturin" develop --release)
    for tool in pp_hj pp_hj_cache; do
        ln -sfn "$target/release/$tool" "{{ venv }}/bin/$tool"
    done
    echo
    echo "pp_hj, pp_hj_cache and the Python module pp_hj are installed in {{ venv }}."
    if [ "${VIRTUAL_ENV:-}" != "{{ venv }}" ]; then
        echo "Activate it with: source {{ venv }}/bin/activate"
    fi

# Download and install the official grid, once (arguments go to `pp_hj grids fetch`, e.g. --dir DIR)
grids *args:
    pp_hj grids fetch "$@"

# Run the Rust and the Python test suites (set SYMBOLICA_LICENSE first, see the README)
test:
    cargo test --release -p pp_hj
    "{{ python }}" -m pip install --quiet pytest
    cd crates/pp_hj_py && "{{ python }}" -m pytest tests

# Install the examples' dependencies, then run the script's short tour (the grid nodes only)
examples: _example-requirements
    "{{ python }}" example/steer.py --smoke

# Open the example notebook in marimo (arguments go to `marimo edit`, e.g. --port 2718)
notebook *args: _example-requirements
    "{{ python }}" -m marimo edit example/notebook.py "$@"

# marimo and altair in the environment of pp_hj: installed once, then only checked
_example-requirements:
    #!/usr/bin/env bash
    set -euo pipefail
    if [ ! -x "{{ python }}" ]; then
        echo "no Python environment at {{ venv }}: run \`just dev-install\` first" >&2
        exit 1
    fi
    has() { "{{ python }}" -c 'import importlib.util as u, sys; sys.exit(not all(u.find_spec(m) for m in sys.argv[1:]))' "$@"; }
    if ! has pp_hj; then
        echo "the Python module pp_hj is not installed in {{ venv }}: run \`just dev-install\` first" >&2
        exit 1
    fi
    if ! has marimo altair; then
        echo "installing marimo and altair (example/requirements.txt) into {{ venv }}"
        "{{ python }}" -m pip install --quiet -r example/requirements.txt
    fi

# --- The browser build: a wheel for Pyodide (WebAssembly) ---
# Its tools live apart from pp_hj's own environment, in .wasm-tools (or $PP_HJ_WASM_TOOLS):
# pyodide-build needs the Python version of the Pyodide release it targets.

wasm_tools := env_var_or_default("PP_HJ_WASM_TOOLS", justfile_directory() / ".wasm-tools")
wasm_rust := "1.98.0"
wasm_xbuildenv := "314.0.7"
# The Pyodide releases the wheel is tested in: 314.0.0 is the one marimo 0.26 loads.
wasm_pyodide := env_var_or_default("PP_HJ_WASM_PYODIDE", "314.0.0")

# Build the Pyodide (WebAssembly) wheel into OUTDIR; the first run installs the build tools into .wasm-tools
wasm-wheel outdir="dist": _wasm-tools
    #!/usr/bin/env bash
    set -euo pipefail
    export PATH="{{ wasm_tools }}/venv/bin:$PATH"
    export PYODIDE_XBUILDENV_PATH="${PYODIDE_XBUILDENV_PATH:-{{ wasm_tools }}/xbuildenv}"
    export RUSTUP_TOOLCHAIN="${RUSTUP_TOOLCHAIN:-{{ wasm_rust }}}"
    bash scripts/wasm/build_wheel.sh "{{ outdir }}"

# Test the wheel of `just wasm-wheel` under Node in Pyodide (arguments go to scripts/wasm/test_wheel.mjs, e.g. --quick)
wasm-test *args:
    #!/usr/bin/env bash
    set -euo pipefail
    for tool in node curl tar sha256sum; do
        command -v "$tool" >/dev/null || { echo "just wasm-test needs $tool on the PATH" >&2; exit 1; }
    done
    started=$(date +%s)
    for version in {{ wasm_pyodide }}; do
        distribution="{{ wasm_tools }}/pyodide-dist-$version"
        bash scripts/wasm/fetch_pyodide.sh "$version" "$distribution"
        node scripts/wasm/test_wheel.mjs --pyodide "$distribution" "$@"
    done
    echo "just wasm-test: passed in Pyodide {{ wasm_pyodide }}, $(( $(date +%s) - started )) s"

# The build tools of the wheel, installed once: pyodide-build and maturin in a Python 3.14 environment, the Rust target, Pyodide's cross-build environment with its Emscripten SDK
_wasm-tools:
    #!/usr/bin/env bash
    set -euo pipefail
    # git: Pyodide's cross-build environment clones the Emscripten SDK with it
    for tool in uv rustup make cc ar git; do
        command -v "$tool" >/dev/null || { echo "just wasm-wheel needs $tool on the PATH" >&2; exit 1; }
    done
    if [ ! -x "{{ wasm_tools }}/venv/bin/pyodide" ] || [ ! -x "{{ wasm_tools }}/venv/bin/maturin" ]; then
        echo "creating the build environment {{ wasm_tools }}/venv"
        uv venv --python 3.14 "{{ wasm_tools }}/venv"
        uv pip install --python "{{ wasm_tools }}/venv/bin/python" pyodide-build==0.39.0 maturin==1.15.0
    fi
    toolchain="${RUSTUP_TOOLCHAIN:-{{ wasm_rust }}}"
    if ! rustup target list --toolchain "$toolchain" --installed 2>/dev/null | grep -qx wasm32-unknown-emscripten; then
        rustup toolchain install "$toolchain" --profile minimal --target wasm32-unknown-emscripten
    fi
    export PATH="{{ wasm_tools }}/venv/bin:$PATH"
    export PYODIDE_XBUILDENV_PATH="${PYODIDE_XBUILDENV_PATH:-{{ wasm_tools }}/xbuildenv}"
    if [ "$(pyodide xbuildenv version 2>/dev/null || true)" != "{{ wasm_xbuildenv }}" ]; then
        pyodide xbuildenv install "{{ wasm_xbuildenv }}"
    fi

# --- The browser page: the example notebook as a static marimo page ---
# marimo is pinned: a release of marimo fixes the Pyodide its pages load, and 0.26.0 loads
# Pyodide 314.0.0, a release `just wasm-test` tests the wheel in. Playwright drives the browser
# of the page's test. Both live in .wasm-tools/notebook (or $PP_HJ_WASM_TOOLS/notebook).
# HEPKit, which the page loads to draw its Feynman graphs (the `symbolica` package), is pinned
# where the page is exported: GRAPHS in scripts/wasm/export_notebook.py.

wasm_marimo := "0.26.0"
wasm_playwright := "1.61.0"
wasm_notebook_python := wasm_tools / "notebook" / "bin" / "python"

# Export example/notebook.py as a static page, an editable notebook that runs in the browser on the wheel of `just wasm-wheel` (arguments go to scripts/wasm/export_notebook.py: [OUTDIR, default dist/notebook] [--mode run] [--offline] [--no-graphs])
wasm-notebook *args: _wasm-notebook-tools
    #!/usr/bin/env bash
    set -euo pipefail
    # Playwright's browsers (a self-contained page is made with one): the user's, else the tools directory's
    install=""
    if [ -z "${PLAYWRIGHT_BROWSERS_PATH:-}" ]; then
        export PLAYWRIGHT_BROWSERS_PATH="{{ wasm_tools }}/playwright-browsers"
        install="--install-browser"
    fi
    "{{ wasm_notebook_python }}" scripts/wasm/export_notebook.py $install "$@"

# Serve the page of `just wasm-notebook` on this machine, with the headers of a cross-origin isolated page (arguments go to scripts/wasm/serve_notebook.py: [DIRECTORY, default dist/notebook] [--port 8000] [--no-isolation])
wasm-notebook-serve *args:
    @python3 scripts/wasm/serve_notebook.py "$@"

# Test the page of `just wasm-notebook` in a headless browser, exporting it first if needed (arguments go to scripts/wasm/test_notebook.py: [DIRECTORY, default dist/notebook] [--browser firefox] [--mode run] [--offline] [--visits 2] [--color-scheme dark] [--no-isolation] [--interrupt] [--block-graphs] [--screenshot FILE] [--report FILE])
wasm-notebook-test *args: _wasm-notebook-tools
    #!/usr/bin/env bash
    set -euo pipefail
    install=""
    if [ -z "${PLAYWRIGHT_BROWSERS_PATH:-}" ]; then
        export PLAYWRIGHT_BROWSERS_PATH="{{ wasm_tools }}/playwright-browsers"
        install="--install-browser"
    fi
    "{{ wasm_notebook_python }}" scripts/wasm/test_notebook.py $install "$@"

# marimo and Playwright in a Python environment of their own, installed once
_wasm-notebook-tools:
    #!/usr/bin/env bash
    set -euo pipefail
    command -v uv >/dev/null || { echo "the browser page needs uv on the PATH (https://docs.astral.sh/uv)" >&2; exit 1; }
    python="{{ wasm_notebook_python }}"
    installed() { "$python" -c 'from importlib.metadata import version; print(version("marimo"), version("playwright"))' 2>/dev/null || true; }
    if [ ! -x "$python" ] || [ "$(installed)" != "{{ wasm_marimo }} {{ wasm_playwright }}" ]; then
        echo "installing marimo {{ wasm_marimo }} and Playwright {{ wasm_playwright }} into {{ wasm_tools }}/notebook"
        uv venv --quiet --allow-existing --python 3.14 "{{ wasm_tools }}/notebook"
        uv pip install --quiet --python "$python" "marimo=={{ wasm_marimo }}" "playwright=={{ wasm_playwright }}"
    fi
