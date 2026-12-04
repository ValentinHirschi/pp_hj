"""Check a freshly built Pyodide wheel of pp_hj before it is published.

    python3 check_wheel.py WHEEL PATHS_FILE KEEP

The wheel must hold exactly one extension module, `pp_hj/_pp_hj.abi3.so`, and it must be a
WebAssembly module (a developer checkout can hold a native one left by `maturin develop`); no
byte code; and none of the directories listed in PATHS_FILE (one per line: the directories of
the build machine, see remap_paths.py) may occur in any of its files, the module or the
metadata, unless KEEP is 1.
"""

import sys
from zipfile import ZipFile


def main() -> int:
    wheel, paths_file, keep = sys.argv[1], sys.argv[2], sys.argv[3] == "1"
    with open(paths_file, encoding="utf-8") as handle:
        paths = [line.strip() for line in handle if line.strip()]
    problems = []
    with ZipFile(wheel) as archive:
        names = archive.namelist()
        modules = [name for name in names if name.endswith((".so", ".pyd", ".dylib", ".wasm"))]
        if modules != ["pp_hj/_pp_hj.abi3.so"]:
            problems.append(f"expected the one module pp_hj/_pp_hj.abi3.so, found {modules}")
        stray = [name for name in names if "__pycache__" in name or name.endswith((".pyc", ".pyo"))]
        if stray:
            problems.append(f"byte code in the wheel: {stray[:5]}")
        for needed in ("pp_hj/__init__.py", "pp_hj/_pp_hj.pyi", "pp_hj/py.typed"):
            if needed not in names:
                problems.append(f"{needed} is missing")
        found: dict[str, int] = {}
        size = 0
        for name in names:
            content = archive.read(name)
            if name in modules:
                size += len(content)
                if content[:4] != b"\0asm":
                    problems.append(f"{name} is not a WebAssembly module")
            for path in paths:
                count = content.count(path.encode())
                if count:
                    found[f"{path} in {name}"] = count
        unpacked = sum(info.file_size for info in archive.infolist())
    print(f"{wheel.rsplit('/', 1)[-1]}: {len(names)} files, {unpacked / 1e6:.1f} MB unpacked, module {size / 1e6:.1f} MB")
    if found:
        listing = ", ".join(f"{path} ({count} times)" for path, count in sorted(found.items()))
        message = f"the wheel contains directories of the build machine: {listing}"
        if keep:
            print(f"note: {message}")
        else:
            problems.append(message + " (WASM_KEEP_PATHS=1 accepts them)")
    else:
        print(f"no directory of the build machine in the {len(names)} files of the wheel ({len(paths)} searched)")
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
