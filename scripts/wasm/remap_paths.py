"""The directories of the build machine that the compiler would write into the module, and the
flags that replace them by neutral names.

    cargo metadata --format-version 1 | python3 remap_paths.py REPOSITORY_ROOT

prints one line `flag --remap-path-prefix=FROM=TO` per directory, in the order rustc must get
them (when several match a path the last one wins, so the longer directory comes later), the
same pairs as `map FROM<tab>TO` for `sanitize_wheel.py` (which rewrites the wheel's metadata),
and one line `path FROM` per directory that must not appear in the wheel: the same directories
and the home directory. `check_wheel.py` searches the finished wheel for the `path` lines.
"""

import json
import os
import subprocess
import sys
from pathlib import Path


def main() -> None:
    root = Path(sys.argv[1]).resolve()
    metadata = json.load(sys.stdin)
    cargo_home = Path(os.environ.get("CARGO_HOME") or Path.home() / ".cargo").resolve()
    remap: dict[Path, str] = {root: "/pp_hj", cargo_home: "/cargo"}
    # dependencies taken from a directory outside the repository (a `path` dependency)
    for package in metadata["packages"]:
        if package.get("source") is None:
            directory = Path(package["manifest_path"]).resolve().parent
            if root != directory and root not in directory.parents:
                remap[directory] = f"/src/{package['name']}"
    # generated sources (the output of build scripts) live in the build or target directory
    for key, name in (("build_directory", "/build"), ("target_directory", "/target")):
        if metadata.get(key):
            remap.setdefault(Path(metadata[key]).resolve(), name)
    try:
        sysroot = subprocess.run(["rustc", "--print", "sysroot"], capture_output=True, text=True, check=True).stdout.strip()
        remap.setdefault(Path(sysroot).resolve(), "/rust")
    except (OSError, subprocess.CalledProcessError):
        pass
    for directory in sorted(remap, key=lambda path: len(str(path))):
        print(f"flag --remap-path-prefix={directory}={remap[directory]}")
        print(f"map {directory}\t{remap[directory]}")
    forbidden = set(remap) | {Path.home().resolve()}
    for directory in sorted(forbidden, key=str):
        # a directory as short as `/` or `/usr` would match everything
        if len(directory.parts) >= 3:
            print(f"path {directory}")


if __name__ == "__main__":
    main()
