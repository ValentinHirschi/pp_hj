"""Replace the directories of the build machine in the metadata of a wheel by neutral names.

    python3 sanitize_wheel.py WHEEL MAP_FILE

maturin writes a software bill of materials into the wheel (`.dist-info/sboms/*.cyclonedx.json`)
that names every crate taken from a directory by its absolute path: the checkout itself, and any
`path` dependency. MAP_FILE has one `FROM<tab>TO` pair per line (remap_paths.py); every text
file of the wheel is rewritten with them, longest directory first, and RECORD gets the new
hashes and sizes. The extension module is not touched: its paths are remapped by the compiler.

The bill of materials names the crates by file URLs, in which a space of a directory's name is
`%20`: a directory is replaced as it is and with any of its characters percent-encoded.
"""

import base64
import hashlib
import re
import sys
from pathlib import Path
from zipfile import ZipFile


def anywhere(directory: str) -> "re.Pattern[bytes]":
    """`directory` as it is written in a file: plainly, or with any of its bytes percent-encoded
    (a file URL: `/a b` is `/a%20b`)."""
    return re.compile(b"".join(b"(?:%s|%%%02X|%%%02x)" % (re.escape(bytes([byte])), byte, byte) for byte in directory.encode()))


def main() -> None:
    wheel, map_file = Path(sys.argv[1]), Path(sys.argv[2])
    pairs = [line.split("\t") for line in map_file.read_text(encoding="utf-8").splitlines() if "\t" in line]
    pairs.sort(key=lambda pair: len(pair[0]), reverse=True)
    with ZipFile(wheel) as archive:
        entries = [(info, archive.read(info)) for info in archive.infolist()]
    changed: dict[str, bytes] = {}
    for info, data in entries:
        if info.filename.endswith((".so", "/RECORD")):
            continue
        new = data
        for old, replacement in pairs:
            new = anywhere(old).sub(replacement.encode(), new)
        if new != data:
            changed[info.filename] = new
    if not changed:
        print(f"{wheel.name}: no directory of the build machine in the metadata")
        return
    record_name = next(info.filename for info, _ in entries if info.filename.endswith(".dist-info/RECORD"))
    lines = []
    for line in dict((info.filename, data) for info, data in entries)[record_name].decode("utf-8").splitlines():
        name = line.rsplit(",", 2)[0]
        if name in changed:
            digest = base64.urlsafe_b64encode(hashlib.sha256(changed[name]).digest()).rstrip(b"=").decode()
            line = f"{name},sha256={digest},{len(changed[name])}"
        lines.append(line)
    changed[record_name] = ("\n".join(lines) + "\n").encode()
    temporary = wheel.with_suffix(".whl.tmp")
    with ZipFile(temporary, "w") as archive:
        for info, data in entries:
            archive.writestr(info, changed.get(info.filename, data), compress_type=info.compress_type)
    with ZipFile(temporary) as archive:
        bad = archive.testzip()
        if bad is not None:
            temporary.unlink()
            sys.exit(f"the rewritten wheel failed its check at {bad}")
    temporary.replace(wheel)
    names = sorted(name for name in changed if name != record_name)
    print(f"{wheel.name}: directories of the build machine replaced in {', '.join(names)}")


if __name__ == "__main__":
    main()
