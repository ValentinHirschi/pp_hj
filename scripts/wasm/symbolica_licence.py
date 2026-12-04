"""Symbolica's licence file in a wheel of pp_hj.

A wheel of pp_hj holds Symbolica, compiled into its module and unchanged. Symbolica's licence
asks that every copy passed on carries the complete text of that licence. The text is taken
from the very source the wheel was compiled from, the checkout that cargo resolved, so it can
never be that of another version; it is copied byte for byte.

    cargo metadata --locked --format-version 1 | python3 symbolica_licence.py locate
        prints the path of the licence file of the package `symbolica` (the file its manifest
        names as `license-file`), or fails saying what is missing

    python3 symbolica_licence.py add WHEEL LICENCE_FILE
        puts LICENCE_FILE into WHEEL as `<name>-<version>.dist-info/licenses/symbolica/<file name>`,
        next to pp_hj's own LICENSE, names it in METADATA (`License-File`), makes the licence
        expression of the wheel name both licences (`License-Expression: 0BSD AND
        LicenseRef-Symbolica-Source-Available-1.0`: the expression describes the whole archive,
        which holds Symbolica) and records the changes in RECORD. A wheel that has all of this
        already is left as it is.

`just wasm-wheel` (scripts/wasm/build_wheel.sh) runs both, the first before it compiles
anything. They work on a native wheel of `maturin build` as well.
"""

from __future__ import annotations

import base64
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile, ZipInfo

# the directory of the licence inside `dist-info/licenses/`, and so in a page made from the wheel
DIRECTORY = "symbolica"
# how the wheel's licence expression names Symbolica's licence, which has no SPDX identifier
SYMBOLICA_REF = "LicenseRef-Symbolica-Source-Available-1.0"


def fail(message: str) -> "NoReturn":  # noqa: F821
    sys.exit(f"Symbolica's licence: {message}")


def locate(metadata: dict) -> Path:
    packages = [package for package in metadata.get("packages", []) if package.get("name") == "symbolica"]
    if len(packages) != 1:
        fail(f"cargo resolved {len(packages)} packages named symbolica, expected one")
    package = packages[0]
    named = package.get("license_file")
    if not named:
        fail(
            f"symbolica {package.get('version')} ({package.get('source')}) names no licence file in its manifest: "
            "the wheel cannot be given the licence of the Symbolica it holds"
        )
    path = Path(package["manifest_path"]).parent / named
    if not path.is_file() or path.stat().st_size == 0:
        fail(f"the licence file {named} of symbolica {package.get('version')} is missing or empty in cargo's checkout of it")
    return path


def with_symbolica(expression: str) -> str:
    """The licence expression of a wheel that also holds Symbolica."""
    if SYMBOLICA_REF in expression:
        return expression
    if any(f" {operator} " in expression for operator in ("AND", "OR", "WITH")):
        expression = f"({expression})"
    return f"{expression} AND {SYMBOLICA_REF}"


def record_line(name: str, content: bytes) -> str:
    digest = base64.urlsafe_b64encode(hashlib.sha256(content).digest()).rstrip(b"=").decode()
    return f"{name},sha256={digest},{len(content)}"


def add(wheel: Path, licence: Path) -> None:
    content = licence.read_bytes()
    with ZipFile(wheel) as archive:
        entries = [(info, archive.read(info)) for info in archive.infolist()]
    names = [info.filename for info, _ in entries]
    records = [name for name in names if name.endswith(".dist-info/RECORD") and name.count("/") == 1]
    if len(records) != 1:
        fail(f"{wheel.name} is not a wheel: {len(records)} RECORD files")
    dist_info = records[0].rsplit("/", 1)[0]
    relative = f"{DIRECTORY}/{licence.name}"
    target = f"{dist_info}/licenses/{relative}"
    held = dict((info.filename, data) for info, data in entries)
    has_file = held.get(target) == content
    if target in held and not has_file:
        fail(f"{wheel.name} holds another file as {target}")
    metadata_name = f"{dist_info}/METADATA"
    head, separator, body = held[metadata_name].decode("utf-8").partition("\n\n")
    lines = head.split("\n")
    before = list(lines)
    if f"License-File: {relative}" not in lines:
        # after the licence files that are named already, else at the end of the header
        last = max((i for i, line in enumerate(lines) if line.startswith("License-File:")), default=len(lines) - 1)
        lines.insert(last + 1, f"License-File: {relative}")
    for i, line in enumerate(lines):
        if line.startswith("License-Expression:"):
            lines[i] = f"License-Expression: {with_symbolica(line.partition(':')[2].strip())}"
    if has_file and lines == before:
        print(f"{wheel.name}: holds Symbolica's licence already ({target})")
        return
    metadata = ("\n".join(lines) + separator + body).encode("utf-8")
    record = []
    for line in held[records[0]].decode("utf-8").splitlines():
        name = line.rsplit(",", 2)[0]
        if name == metadata_name:
            record.append(record_line(metadata_name, metadata))
            if not has_file:
                record.append(record_line(target, content))
        else:
            record.append(line)
    temporary = wheel.with_suffix(".whl.tmp")
    with ZipFile(temporary, "w") as archive:
        for info, data in entries:
            if info.filename == metadata_name:
                if not has_file:
                    # the licence goes in before the metadata: the dist-info files stay last
                    added = ZipInfo(target, date_time=info.date_time)
                    added.external_attr = info.external_attr
                    archive.writestr(added, content, compress_type=info.compress_type)
                data = metadata
            elif info.filename == records[0]:
                data = ("\n".join(record) + "\n").encode("utf-8")
            archive.writestr(info, data, compress_type=info.compress_type)
    with ZipFile(temporary) as archive:
        bad = archive.testzip()
        if bad is not None or archive.read(target) != content:
            temporary.unlink()
            fail(f"the rewritten wheel failed its check at {bad or target}")
    temporary.replace(wheel)
    print(f"{wheel.name}: Symbolica's licence is {target} ({len(content)} bytes, sha256 {hashlib.sha256(content).hexdigest()}), named in the metadata")


def main() -> None:
    if sys.argv[1:] == ["locate"]:
        print(locate(json.load(sys.stdin)))
    elif len(sys.argv) == 4 and sys.argv[1] == "add":
        add(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
