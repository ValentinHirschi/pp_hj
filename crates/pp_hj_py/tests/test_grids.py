"""pp_hj.grids on a small grid made of the shipped banks (no download): status, pack,
install, verify, the displays, the progress states, the refusals, and save_grid."""

import hashlib
import shutil

import pytest

import pp_hj

from conftest import REPOSITORY


def sha256(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def small_grid(tmp_path):
    """The shipped banks laid out as a grid (an unidentified base: not the official one)."""
    grid = tmp_path / "grid"
    (grid / "qcd").mkdir(parents=True)
    cache = REPOSITORY / "data" / "cache"
    for family in ("planar", "nonplanar"):
        shutil.copy(cache / f"{family}.pphj", grid / f"{family}-full.pphj")
    for bank in sorted((cache / "qcd").glob("qcd-*.pphj")):
        shutil.copy(bank, grid / "qcd" / bank.name)
    (grid / "README.txt").write_text("a test grid\n")
    files = sorted(p.relative_to(grid).as_posix() for p in grid.rglob("*") if p.is_file())
    (grid / "SHA256SUMS").write_text("".join(f"{sha256(grid / f)}  {f}\n" for f in files))
    return grid


@pytest.mark.native("grid archives (pack and install)")
def test_status_pack_install_verify(small_grid, tmp_path):
    status = pp_hj.grids.status(small_grid)
    assert isinstance(status, pp_hj.grids.GridStatus) and isinstance(status, dict)
    assert status["kind"] == "unidentified"
    assert {b["path"] for b in status["banks"]} >= {"planar-full.pphj", "qcd/qcd-2l-top.pphj"}
    assert "grid status" in status._repr_html_() and status.to_text().startswith("grid directory")
    states = pp_hj.progress.Recorder()
    packed = pp_hj.grids.pack(tmp_path / "small.tar.zst", dir=small_grid, description="test", progress=states)
    assert packed["kind"] == "full" and packed["sha256"] in packed["install_command"]
    assert packed["manifest"]["description"] == "test"
    assert states.last["finished"] and states.last["status"] == "done"
    again = pp_hj.grids.pack(tmp_path / "again" / "small.tar.zst", dir=small_grid, description="test", progress=False)
    assert again["sha256"] == packed["sha256"]
    target = tmp_path / "installed"
    report = pp_hj.grids.install(tmp_path / "small.tar.zst", packed["sha256"], dir=target, progress=False)
    assert report["kind"] == "full" and report["action"] == "installed"
    assert "installed into" in report.to_text() and report._repr_html_()
    installed = pp_hj.grids.status(target)
    assert installed["kind"] == "enhanced" and installed.ok, installed["problems"]
    assert installed["base_records"] == status["base_records"]
    checked = pp_hj.grids.verify(target, progress=False)
    assert checked["ok"], checked["problems"]
    with pytest.raises(pp_hj.CacheError, match="SHA-256"):
        pp_hj.grids.install(tmp_path / "small.tar.zst", "0" * 64, dir=tmp_path / "other", progress=False)
    with pytest.raises(ValueError, match="grown records"):
        pp_hj.grids.pack(tmp_path / "overlay.tar.zst", dir=small_grid, grown_only=True, progress=False)
    # a grown layer elsewhere is packed from where it is named (and, empty, refused alike)
    with pytest.raises(ValueError, match="grown records"):
        pp_hj.grids.pack(
            tmp_path / "overlay.tar.zst", dir=small_grid, grown_dir=tmp_path / "layer", grown_only=True, progress=False
        )
    # the reports keep their operation through pickle, and say whether it succeeded
    import pickle

    for result in (packed, report, checked):
        copy = pickle.loads(pickle.dumps(result))
        assert copy.operation == result.operation and copy.to_text() == result.to_text()
        assert copy.ok and result.ok
    assert pickle.loads(pickle.dumps(status)).to_text() == status.to_text()


@pytest.mark.native("the browser build has no command that installs a grid (its status: tests/wasm)")
def test_the_status_of_a_missing_grid_names_the_command(tmp_path):
    status = pp_hj.grids.status(tmp_path / "nothing")
    assert status["kind"] == "none" and not status.ok
    assert "pp_hj grids fetch" in status.to_text()


def test_a_calculator_without_growth_writes_nothing(tmp_path):
    calc = pp_hj.Calculator()
    assert not calc.grows_grid
    assert calc.save_grid() == {"layer": None, "qcd": [], "electroweak": [], "growth": None, "ew_grown": 0}
