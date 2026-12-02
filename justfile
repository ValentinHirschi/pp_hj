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
