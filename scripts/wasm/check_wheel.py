"""Check a freshly built Pyodide wheel of pp_hj before it is published.

    python3 check_wheel.py WHEEL PATHS_FILE KEEP SYMBOLICA_LICENCE

The wheel must hold exactly one extension module, `pp_hj/_pp_hj.abi3.so`, and it must be a
WebAssembly module (a developer checkout can hold a native one left by `maturin develop`); no
byte code; and none of the directories listed in PATHS_FILE (one per line: the directories of
the build machine, see remap_paths.py) may occur in any of its files, the module or the
metadata, plainly or percent-encoded as in a file URL, unless KEEP is 1. It must carry pp_hj's
own licence and, byte for byte, the licence file SYMBOLICA_LICENCE of the Symbolica it was
compiled from (symbolica_licence.py), both named in its metadata: the module holds Symbolica,
whose licence every copy must come with.
"""

import sys
from pathlib import Path
from zipfile import ZipFile

from sanitize_wheel import anywhere


def main() -> int:
    wheel, paths_file, keep, licence = sys.argv[1], sys.argv[2], sys.argv[3] == "1", Path(sys.argv[4])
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
                # in the metadata also with characters percent-encoded (file URLs); the module
                # holds paths only as the compiler wrote them
                count = content.count(path.encode()) if name in modules else len(anywhere(path).findall(content))
                if count:
                    found[f"{path} in {name}"] = count
        unpacked = sum(info.file_size for info in archive.infolist())
        # the licences: pp_hj's own, and Symbolica's exactly as the compiled source has it
        dist_info = next((name.split("/")[0] for name in names if name.endswith(".dist-info/METADATA")), "")
        header = archive.read(f"{dist_info}/METADATA").decode("utf-8").partition("\n\n")[0].splitlines() if dist_info else []
        for relative, source in (("LICENSE", None), (f"symbolica/{licence.name}", licence)):
            name = f"{dist_info}/licenses/{relative}"
            if name not in names:
                problems.append(f"{name} is missing")
            elif source is not None and archive.read(name) != source.read_bytes():
                problems.append(f"{name} differs from the licence file of the Symbolica that was compiled")
            if f"License-File: {relative}" not in header:
                problems.append(f"the metadata does not name the licence file {relative}")
        # the licence expression describes the whole archive, which holds Symbolica
        for line in header:
            if line.startswith("License-Expression:") and "LicenseRef-Symbolica" not in line:
                problems.append(f"the licence expression of the wheel does not name Symbolica's licence ({line})")
    print(f"{wheel.rsplit('/', 1)[-1]}: {len(names)} files, {unpacked / 1e6:.1f} MB unpacked, module {size / 1e6:.1f} MB")
    if not any("licen" in problem for problem in problems):
        print(f"pp_hj's licence and Symbolica's ({licence.name}, {licence.stat().st_size} bytes, unchanged) are in the wheel")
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
