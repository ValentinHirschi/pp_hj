"""Rewrite a wheel with Zstandard (level 22) entries: the form to host for micropip.

    python3 zstd_wheel.py SOURCE.whl DESTINATION.whl

Pyodide 314 (Python 3.14) reads such a wheel; PyPI accepts stored and Deflate entries only, so
the Deflate wheel stays the one to upload there. File contents and RECORD are unchanged.
"""

import copy
import shutil
import sys
from pathlib import Path
from zipfile import ZipFile

try:
    from zipfile import ZIP_ZSTANDARD
except ImportError:
    sys.exit("the Zstandard copy needs Python 3.14 or later (WASM_ZSTD=0 skips it)")


def main() -> None:
    source, destination = Path(sys.argv[1]), Path(sys.argv[2])
    temporary = destination.with_suffix(".whl.tmp")
    with ZipFile(source) as reader_archive, ZipFile(temporary, "w") as writer_archive:
        writer_archive.comment = reader_archive.comment
        for info in reader_archive.infolist():
            entry = copy.copy(info)
            entry.compress_type, entry.compress_level = ZIP_ZSTANDARD, 22
            with reader_archive.open(info) as reader, writer_archive.open(entry, "w") as writer:
                shutil.copyfileobj(reader, writer)
    with ZipFile(temporary) as archive:
        bad = archive.testzip()
        if bad is not None:
            temporary.unlink()
            sys.exit(f"the Zstandard wheel failed its check at {bad}")
    temporary.replace(destination)
    print(f"{destination.name}: {source.stat().st_size} bytes with Deflate, {destination.stat().st_size} with Zstandard level 22")


if __name__ == "__main__":
    main()
