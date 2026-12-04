"""The grid: install the official grid, check it, grow it during runs, and share it.

pp_hj reads its pre-filled point banks (the electroweak full grid and the QCD grid) from the
grid directory: ``$PP_HJ_CACHE_DIR`` if set, else ``~/.local/share/pp_hj/grids``
(``$XDG_DATA_HOME/pp_hj/grids``) once it exists.

>>> import pp_hj
>>> pp_hj.grids.fetch()          # doctest: +SKIP   (1.64 GB download, 3.9 GB installed)
>>> pp_hj.grids.status()         # doctest: +SKIP

* ``fetch()`` downloads the official grid ``pp_hj-grids-v1.tar.zst`` (release
  ``grids-v1``), checks its size and SHA-256, extracts it while hashing every file,
  checks every file against ``SHA256SUMS``, opens every bank and puts the files into
  place. An interrupted download resumes; nothing unchecked is ever installed.
* ``install(path_or_url, sha256=None)`` does the same for an archive downloaded by hand
  or shared with you: the official one or a full grid replace the base grid, an overlay
  of grown records is merged into the grown layer.
* ``status()`` and ``verify()``: what is installed where, and whether it checks out.
* ``pack(output, ...)``: a deterministic ``.tar.zst`` of the current grid (the base with
  the grown records merged in, or with ``grown_only=True`` the grown records alone), with
  a manifest, a README and ``SHA256SUMS``, ready to share.

The grid grows during runs with ``Calculator(grow_grid=True)``: both engines keep their
useful transported results and write them into ``<grid>/grown`` at the end of every
evaluation. Results are dicts with displays for marimo and Jupyter; ``progress`` works as
for evaluations (``pp_hj.progress``), and Ctrl-C stops a download (kept, to be resumed),
an extraction (nothing installed) or a pack.

The browser build (the Pyodide wheel; ``pp_hj.build_info()["grid_archives"]`` is False) has
no grid to install: it computes from the data inside the library (the electroweak bank and
the 44 shipped QCD nodes). There ``fetch``, ``install`` and ``pack`` raise
``pp_hj.UnsupportedError``; ``status`` and ``verify`` work, and ``status`` displays as the one
sentence that says so (its dict is what it is anywhere: ``kind`` is ``"none"``).
"""

from __future__ import annotations

import os

from . import _html as H
from . import _pp_hj

__all__ = ["GridReport", "GridStatus", "fetch", "install", "pack", "status", "verify"]

# What a build without the grid archives says where a native build names the command that
# installs the grid.
_NO_ARCHIVES = (
    "the browser build runs without a grid: it computes from the data inside the library (the electroweak bank "
    "and the 44 shipped QCD nodes)"
    if _pp_hj.build_info()["platform"] == "webassembly"
    else "this build cannot install a grid (it was compiled without the grid archives)"
)


def _path(value) -> str | None:
    return None if value is None else os.fspath(value)


def _gb(n) -> str:
    n = float(n or 0)
    if n >= 1e9:
        return f"{n / 1e9:.2f} GB"
    if n >= 1e6:
        return f"{n / 1e6:.1f} MB"
    if n >= 1e3:
        return f"{n / 1e3:.1f} kB"
    return f"{int(n)} B"


class _GridResult(dict):
    """A dict with an HTML display (marimo, Jupyter) and ``to_text()``."""

    _title = "pp_hj · grid"

    def _repr_html_(self) -> str:
        return H.page(H.header(self._title, H.esc(self._subtitle())) + self._body())

    def _mime_(self) -> tuple[str, str]:
        return ("text/html", self._repr_html_())

    def _subtitle(self) -> str:  # pragma: no cover - overridden
        return ""

    def _body(self) -> str:  # pragma: no cover - overridden
        return ""

    def to_text(self) -> str:  # pragma: no cover - overridden
        return dict.__repr__(self)

    def __reduce__(self):
        return (type(self), (dict(self),))


def _bank_table(banks, columns) -> str:
    head = [label for label, _ in columns]
    rows = []
    for bank in banks:
        cells = "".join(H.td(H.esc(render(bank))) for _, render in columns)
        rows.append(f"<tr>{cells}</tr>")
    return H.table([H.th(h) for h in head], rows)


class GridStatus(_GridResult):
    """``pp_hj.grids.status()``: the grid directory, what is installed (``kind``:
    ``official``, ``enhanced``, ``unidentified``, ``incomplete`` or ``none``), the banks of
    the base and grown layers with their records, the disk use and the quick checks
    (``ok``, ``problems``)."""

    _title = "pp_hj · grid status"

    @property
    def ok(self) -> bool:
        return bool(self.get("ok"))

    def _identity(self) -> str:
        kind = self.get("kind")
        if kind == "official":
            return "the official grid pp_hj-grids-v1"
        if kind == "enhanced":
            manifest = self.get("manifest") or {}
            return (
                f"the enhanced grid {self.get('name')} (base {manifest.get('base', {}).get('name')}, "
                f"{manifest.get('grown', {}).get('records', 0)} records added)"
            )
        return {
            "incomplete": "an interrupted installation",
            "unidentified": "files without a known identity",
        }.get(kind, "no grid")

    def _no_grid_by_design(self) -> bool:
        """The browser build with no grid directory: how it runs, not a problem to report."""
        return (
            _pp_hj.build_info()["platform"] == "webassembly" and self.get("kind") == "none" and not self.get("exists")
        )

    def _subtitle(self) -> str:
        if self._no_grid_by_design():
            return ""
        return f"{self.get('directory')} ({self.get('origin')})"

    def _body(self) -> str:
        if self._no_grid_by_design():
            return f"<p>{H.esc(_NO_ARCHIVES)}</p>"
        badge = H.badge("ok", "checks out") if self.ok else H.badge("fail", "problems")
        summary = (
            f"<p>{H.esc(self._identity())} {badge}<br>"
            f"{self.get('base_records', 0):,} records in the base grid, {self.get('grown_records', 0):,} grown "
            f"({H.esc(self.get('grown_directory'))}); {_gb(self.get('disk_bytes'))} on disk</p>"
        )
        table = _bank_table(
            self.get("banks", []),
            [
                ("layer", lambda b: b.get("layer", "")),
                ("bank", lambda b: b.get("path", "")),
                ("family", lambda b: f"{b.get('family', '')} {b.get('mass') or ''}".strip()),
                ("records", lambda b: f"{b.get('records', 0):,}"),
                ("size", lambda b: _gb(b.get("bytes"))),
            ],
        )
        problems = "".join(f"<li>{H.esc(p)}</li>" for p in self.get("problems", []))
        hint = self.get("hint")
        tail = (f"<ul>{problems}</ul>" if problems else "") + (
            f"<p>install it with <code>{H.esc(hint)}</code> or <code>pp_hj.grids.fetch()</code></p>" if hint else ""
        )
        if not hint and self.get("kind") == "none" and not _pp_hj.build_info()["grid_archives"]:
            tail += f"<p>{H.esc(_NO_ARCHIVES)}</p>"
        return summary + table + tail

    def to_text(self) -> str:
        if self._no_grid_by_design():
            return _NO_ARCHIVES
        lines = [f"grid directory: {self.get('directory')} ({self.get('origin')})", f"installed: {self._identity()}"]
        for b in self.get("banks", []):
            family = f"{b.get('family', '')} {b.get('mass') or ''}".strip()
            lines.append(f"  {b['layer']:<5} {b['path']:<36} {family:<14} {b['records']:>9} records")
        lines.append(
            f"records: {self.get('base_records', 0)} base, {self.get('grown_records', 0)} grown; "
            f"disk {_gb(self.get('disk_bytes'))}; {'ok' if self.ok else 'problems: ' + '; '.join(self.get('problems', []))}"
        )
        if self.get("hint"):
            lines.append(f"install it with: {self['hint']} (or pp_hj.grids.fetch())")
        elif self.get("kind") == "none" and not _pp_hj.build_info()["grid_archives"]:
            lines.append(_NO_ARCHIVES)
        return "\n".join(lines)


class GridReport(_GridResult):
    """The report of ``fetch``, ``install``, ``verify`` or ``pack``: what was done, with the
    banks and their records (``banks``), the archive (size, SHA-256) and, for ``pack``, the
    command the recipient runs (``install_command``)."""

    def __init__(self, data=(), operation: str = ""):
        super().__init__(data)
        self.operation = operation

    @property
    def ok(self) -> bool:
        """Whether the operation succeeded: the grid checks out (``verify``), was installed or
        merged or is present (``fetch``, ``install``), the archive was written (``pack``)."""
        if self.operation == "verify":
            return bool(self.get("ok"))
        if self.operation == "pack":
            return bool(self.get("sha256"))
        return self.get("action") in ("installed", "present", "merged", "finished")

    def __reduce__(self):
        return (type(self), (dict(self), self.operation))

    @property
    def _title(self) -> str:
        return f"pp_hj · grids {self.operation}"

    def _subtitle(self) -> str:
        return str(self.get("directory") or self.get("output") or "")

    def _lines(self) -> list[str]:
        op = self.operation
        lines = []
        if op in ("fetch", "install"):
            what = {"official": "the official grid", "full": "the full grid", "overlay": "the overlay"}.get(
                self.get("kind"), "the grid"
            )
            action = {"present": "is installed already in", "merged": "merged into the grown layer of"}.get(
                self.get("action"), "installed into"
            )
            lines.append(f"{what} {self.get('name')} {action} {self.get('directory')}")
            archive = self.get("archive")
            if archive:
                lines.append(
                    f"archive {archive['path']} ({_gb(archive['bytes'])}, SHA-256 {archive['sha256']})"
                    + (", deleted" if archive.get("deleted") else "")
                )
            base = self.get("base")
            if base:
                lines.append(f"base: {base['name']}" + (" (the official grid)" if base.get("official") else ""))
            made = self.get("made_with")
            if made:
                by = f" by {self['author']}" if self.get("author") else ""
                lines.append(f"made with pp_hj {made['pp_hj']} (commit {made['commit']}){by}")
            if self.get("description"):
                lines.append(f"description: {self['description']}")
            lines += [f"note: {n}" for n in self.get("notes", [])]
        elif op == "verify":
            lines.append(("ok: " if self.get("ok") else "FAILED: ") + f"{len(self.get('files', {}))} files checked")
            lines += [f"problem: {p}" for p in self.get("problems", [])]
        elif op == "pack":
            lines.append(f"wrote {self.get('output')} ({_gb(self.get('bytes'))}, SHA-256 {self.get('sha256')})")
            lines.append(f"the recipient runs: {self.get('install_command')}")
        return lines

    def _banks(self):
        if self.operation == "pack":
            return (self.get("manifest") or {}).get("banks", [])
        return self.get("banks", [])

    def _body(self) -> str:
        text = "<br>".join(H.esc(line) for line in self._lines())
        banks = self._banks()
        table = (
            _bank_table(
                banks,
                [
                    ("bank", lambda b: b.get("path", "")),
                    ("records", lambda b: f"{b.get('records', 0):,}"),
                    ("added", lambda b: f"{b.get('added', 0):,}"),
                ],
            )
            if banks
            else ""
        )
        return f"<p>{text}</p>{table}"

    def to_text(self) -> str:
        lines = self._lines()
        for b in self._banks():
            lines.append(f"  {b['path']:<36} {b.get('records', 0):>9} records (+{b.get('added', 0)} added)")
        return "\n".join(lines)


def fetch(dir=None, *, source=None, url=None, keep: bool = False, force: bool = False, progress=True) -> GridReport:
    """Install the official grid ``pp_hj-grids-v1.tar.zst`` (1.64 GB download, 3.9 GB
    installed) into ``dir`` (default ``$PP_HJ_CACHE_DIR``, else
    ``~/.local/share/pp_hj/grids``, where every later run finds it).

    ``source``: a copy of the official archive on disk instead of the download (checked the
    same way, never deleted); ``url``: a mirror; ``keep``: keep the download; ``force``:
    install again when the official grid is installed already. ``progress``: True (a live
    display), False, or a callable (``pp_hj.progress``). Ctrl-C stops the download (it
    resumes next time) or the extraction (nothing is installed).
    """
    data = _pp_hj.grids_fetch(_path(dir), _path(source), url, keep, force, progress)
    return GridReport(data, "fetch")


def install(path_or_url, sha256: str | None = None, *, dir=None, keep: bool = False, progress=True) -> GridReport:
    """Install an archive downloaded by hand or shared with you (a path or an http(s) URL):
    the official grid or a full grid packed by pp_hj replace the base grid, an overlay (grown
    records) is merged into the grown layer after checking that it extends the installed
    grid. ``sha256`` is checked before anything is extracted. The report says what was
    installed: the base, the records added per bank, who and what made it.
    """
    data = _pp_hj.grids_install(os.fspath(path_or_url), sha256, _path(dir), keep, progress)
    return GridReport(data, "install")


def status(dir=None) -> GridStatus:
    """The grid directory and what is installed there: its identity (the official grid, an
    enhanced grid with its base and added records, ...), the records per bank in the base
    and grown layers, the disk use and quick checks (every file present with its size,
    every bank opens). ``verify()`` checks the SHA-256 of every file."""
    return GridStatus(_pp_hj.grids_status(_path(dir)))


def verify(dir=None, *, deep: bool = False, progress=True) -> GridReport:
    """Check the SHA-256 of every file of the grid against its ``SHA256SUMS`` (and the
    official identity compiled into pp_hj); ``deep=True`` also decodes every record and
    checks its accuracy claim (minutes for the full grid)."""
    return GridReport(_pp_hj.grids_verify(_path(dir), deep, progress), "verify")


def pack(
    output,
    *,
    dir=None,
    grown_dir=None,
    grown_only: bool = False,
    description: str | None = None,
    author: str | None = None,
    level: int | None = None,
    threads: int | None = None,
    progress=True,
) -> GridReport:
    """Pack the current grid into ``output`` (``NAME.tar.zst``), deterministic and ready to
    share: the full grid with the grown records merged in (the official layout; at a point
    in both, the more accurate record), or with ``grown_only=True`` an overlay of the grown
    records for a grid with the same base. The archive holds ``PP_HJ_GRID.json`` (base,
    banks, records added, provenance, pp_hj version and commit, your ``description`` and
    ``author``), ``README.txt`` and ``SHA256SUMS``. Safe while runs grow the grid. The
    report has the size, the SHA-256 and the command the recipient runs
    (``install_command``). ``grown_dir``: the grown layer to pack (default the grid's
    ``grown/``; the ``grown_dir`` of a ``Calculator`` that grew a grid it could not write to).
    ``level``: zstd level (12); ``threads``: zstd threads (the bytes do not depend on them).
    A pack needs a base grid its recipients can have (the official one, or one installed
    from an archive).
    """
    data = _pp_hj.grids_pack(
        os.fspath(output), _path(dir), grown_only, description, author, level, threads, progress, _path(grown_dir)
    )
    return GridReport(data, "pack")
