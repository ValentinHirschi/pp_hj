#!/usr/bin/env bash
# Fetch a Pyodide distribution (the npm package `pyodide`: pyodide.mjs, the runtime, the standard
# library and the lock file) into a directory, for the tests of the wheel under Node.
#
#   scripts/wasm/fetch_pyodide.sh VERSION DIRECTORY
#
# The packages the tests load (numpy, micropip, pytest) are fetched from Pyodide's CDN by the
# runtime on first use and kept in the same directory.
set -euo pipefail

version="$1"
directory="$2"
if [ -f "$directory/pyodide.mjs" ]; then
    exit 0
fi
# SHA-256 of the tarballs of the npm registry, for the releases the wheel is tested in
case "$version" in
    314.0.0) expected=a12d8d03a61b5cb52e3575184f298c91ffa29a470cfa4b87308824a52f5f212c ;;
    314.0.7) expected=66b7949e5a0cba2250b586d7e368bf12fb482800748d182c4618254b685ffaa0 ;;
    *) expected="" ;;
esac
scratch="$(mktemp -d)"
trap 'rm -rf "$scratch"' EXIT
echo "fetching Pyodide $version into $directory"
curl -sSfL -o "$scratch/pyodide.tgz" "https://registry.npmjs.org/pyodide/-/pyodide-$version.tgz"
actual="$(sha256sum "$scratch/pyodide.tgz" | cut -d' ' -f1)"
if [ -n "$expected" ] && [ "$actual" != "$expected" ]; then
    echo "pyodide-$version.tgz has SHA-256 $actual, expected $expected" >&2
    exit 1
fi
if [ -z "$expected" ]; then
    echo "note: no SHA-256 is recorded for Pyodide $version (got $actual)"
fi
mkdir -p "$directory"
tar -xzf "$scratch/pyodide.tgz" -C "$directory" --strip-components=1
test -f "$directory/pyodide.mjs"
