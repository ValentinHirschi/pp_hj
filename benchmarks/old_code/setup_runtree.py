#!/usr/bin/env python3
"""Build a private, runnable copy ("run tree") of the old Mathematica code for the pp_hj baseline.

The old higgsew plugin evaluates the two-loop mixed QCD-electroweak form factors of g g > H g with
Mathematica scripts (expew.wls and friends) that expect to live next to a 7 GB grid of boundary values and
that were last run with Mathematica 12. This script assembles, under --runtree, everything the benchmark
runner needs, WITHOUT modifying the original files or the grid:

  ew/                       byte-identical copies of the original EW scripts (checksums verified), plus
    expew_persistent.wls    the persistent-mode scripts DERIVED from expew_fifo.wls / expewmi_fifo.m by the
    expewmi_persistent.m    exact-string edits listed in old_code_edits.py (the diffs are written next to them)
    <family>/atilde_*, preCan_functions_*   copies of the differential-equation data
    <family>/Exists/        the index of grid points, with the glued lines repaired
    <family>/BClist/        a view of the grid: one symbolic link per listed grid point, named with the
                            Hash value of the CURRENT Mathematica version; new files written by the old code
                            land here as ordinary files, so the grid itself is never written to
  hj1l/                     the same for the one-loop top script exphj1l.wls with its own small grid
                            (a pristine template; the runner clones it per worker)
  manifest.json             what was done, with checksums, counts and the Mathematica version

Why the view: the grid files are named BClist_<family>_p<Hash[point]>.txt, where Hash is Mathematica's
expression hash of the list of three exact rationals. Mathematica 15 gives other values than the version
the grid was produced with, so the unchanged old code would not find its own boundary files. Instead of
overriding Hash inside the kernel, the files are re-keyed once: the point stored inside each file is read,
its Hash under the installed kernel is computed, and a link with that name is created. The old code then
runs with the kernel's native Hash and no per-call overhead.

Only the Python standard library is used. One Wolfram kernel is started to compute the hashes.
"""

import argparse
import difflib
import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import old_code_edits  # noqa: E402

# Workspace that holds this checkout and the SCRATCHPAD work area (old plugin, grids, run trees).
# Set PP_HJ_WORKSPACE to override; the default is the parent directory of the repository checkout.
WS = pathlib.Path(os.environ.get("PP_HJ_WORKSPACE", pathlib.Path(__file__).resolve().parents[3]))
OLD_DEFAULT = WS / "SCRATCHPAD/old_impl/higgsew_zip/aschweitzer-higgsew-b117233073e7"
GRID_DEFAULT = WS / "SCRATCHPAD/old_impl/grids_run"
RUNTREE_DEFAULT = WS / "SCRATCHPAD/work/baseline/runtree"

EW_DIR = "ComputationFormFacGGHGEW/mathematicaRoutines"
HJ1L_DIR = "ComputationFormFacGGHGLOQCD/mathematicaRoutines/HJ1L"
FAMILIES = ("Planar_EW1", "NP_EW1")

# SHA-256 of the original files (old plugin commit b117233073e7 and the two grid archives).
SHA256 = {
    f"{EW_DIR}/ExpCan4_Reg.wl": "d1393bb001caa908a45a815898a1534209d10d99453e2805f8119050d87ece92",
    f"{EW_DIR}/expew.wls": "7bea745807ff6a36fb9e4c97d406671c54c0c3e99faf2b658e39634a02304c57",
    f"{EW_DIR}/expewmi.m": "9125389e6a4257a14253a10afc706a030cad40ad5eaa15d64d555e15f396068d",
    f"{EW_DIR}/expew_fifo.wls": "d426c36658604c4c6bcef697c2da8dee02c1d7e8e5c3f66cbc8712dd7fbe83b4",
    f"{EW_DIR}/expewmi_fifo.m": "424ebae797bfe3b50d51ae855e5f05f6b1d5f4759824933f56e4c1f46ad5415f",
    f"{EW_DIR}/FFlist.mx": "6f58fb877f09c633be38e9c5f0de4ba14eb8e4ce36d4f8f5f70da89a273af300",
    f"{EW_DIR}/FFlist.txt": "9792a04749d3756d59c8603acc88e851bdc4175bac9941939eb5c5fc594a17f3",
    f"{HJ1L_DIR}/ExpCan3_Resc.m": "4402d18ea3b065b25786cd6e75d97226edfa0373c8d6690f87ffdaf61effdfd7",
    f"{HJ1L_DIR}/exphj1l.wls": "453927d5d0048b6eaba7a79ad69696162c223bf19482e97a55e9773a6521e637",
    f"{HJ1L_DIR}/FFlist_HJ1L.txt": "0173838919d25bbc27080d6db42165967f0db1fbf3d570c8a417d706e3734707",
    f"{HJ1L_DIR}/HJ1L/HJ1L.m": "c39c76d516203bbcae66e6eb2a179a54a79476a52d7191aa2423f902c6b57dd6",
    f"{HJ1L_DIR}/HJ1L/atilde_HJ1L.txt": "bdd384b242fd4df22b3e46c3d28914656468cb81b36f9609f6448a32d8971479",
    f"{HJ1L_DIR}/HJ1L/preCan_functions_HJ1L.txt": "4fa2e11affb8c66a563d78820a264a8b31b0e0bcb0d379999d83e5fb654cc5c4",
    f"{HJ1L_DIR}/HJ1L/Exists/Exists_BClist_HJ1L_plist.txt": "8b2dbd6894d478cff3ad6126798a48c5d0986f56f411bcfb38a731c8967d682c",
}
GRID_SHA256 = {
    "Planar_EW1/atilde_Planar_EW1.txt": "95442e5f5f1823fa205640219b0e1be8a43d260682af63345314d26fd37865a8",
    "Planar_EW1/preCan_functions_Planar_EW1.txt": "cf342d475a46ad70b23c57e8d53941bff28dfe5b60fa1ce582343eb6c363234e",
    "Planar_EW1/Exists/Exists_BClist_Planar_EW1_plist.txt": "19cc8fb0031b0af419a24aa8a0902849dea12564b79d2d00c0379ee2fa2dc8c0",
    "Planar_EW1/Exists/Exists_BClist_Planar_EW1_pWlist.txt": "678dc7fe9d400eb08a4f96cc075a03c737d7a31b92a7f1c8ee53db2abbd85ba6",
    "Planar_EW1/Exists/Exists_BClist_Planar_EW1_pZlist.txt": "6b06edba8860da4bb2e1f45d54689125197fcefec75953b55212a016736daefc",
    "NP_EW1/atilde_NP_EW1.txt": "becb0221008715452488a4b73a64be95ad869dc8fb54657598fe34a1f28921d9",
    "NP_EW1/preCan_functions_NP_EW1.txt": "d3550909ac51d687e73e520718f7abbf6787712f47d2ae7f3b111da08ae78299",
    "NP_EW1/Exists/Exists_BClist_NP_EW1_plist.txt": "9b0684f4b6506e3635922ed05f8f8ddfcd4f0b3a2588cd0e7c62ff51727ee5f6",
    "NP_EW1/Exists/Exists_BClist_NP_EW1_pWlist.txt": "f63cc75d09b2df1101e1a79353cc5f0061d6d9d10b2045f49b93bd4b733e18f8",
    "NP_EW1/Exists/Exists_BClist_NP_EW1_pZlist.txt": "aa8759b3f6666c217b7e58fd14cfe3efd29d7977c358fe0251abbe25f694fa71",
}

POINT_RULE = re.compile(r"vv\[(\d)\]\s*->\s*([-0-9/\s\\]+?)\s*[,}]")
BRACES = re.compile(r"\{[^{}]*\}")


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verified_copy(source, target, expected):
    actual = sha256(source)
    if actual != expected:
        raise SystemExit(f"checksum mismatch for {source}: expected {expected}, found {actual}")
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, target)


def normalise_point(text):
    """'{a, b, c}' or 'a, b, c' -> ('a', 'b', 'c') with all white space and line continuations removed."""
    return tuple(re.sub(r"[\s\\{}]", "", part) for part in text.split(","))


def stored_point(path):
    """The (s, t, b) point stored at the head of a boundary file, as exact-rational strings."""
    with open(path, "rb") as handle:
        head = handle.read(2000).decode("ascii", "replace")
    values = {}
    for match in POINT_RULE.finditer(head):
        values.setdefault(match.group(1), re.sub(r"[\s\\]", "", match.group(2)))
        if len(values) == 4:
            break
    if not all(key in values for key in "123"):
        return None
    return (values["1"], values["2"], values["3"])


def repair_exists(source, target):
    """Copy an Exists index, splitting glued lines '{..}{..}' (a lost newline between two PutAppend calls).

    Mathematica reads a glued line as the element-wise PRODUCT of the two points, i.e. as a bogus grid
    point without a boundary file. Returns (points, number of glued lines).
    """
    points, glued, lines = [], 0, []
    for line in source.read_text().split("\n"):
        if not line.strip():
            continue
        parts = BRACES.findall(line)
        if not parts or "".join(re.sub(r"\s", "", part) for part in parts) != re.sub(r"\s", "", line):
            raise SystemExit(f"unexpected line in {source}: {line[:120]!r}")
        glued += len(parts) - 1
        for part in parts:
            lines.append(part)
            points.append(normalise_point(part))
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(lines) + "\n")
    return points, glued


def kernel_hashes(kernel, points, workdir, label):
    """Hash[{s, t, b}] under the installed kernel for a list of exact-rational points."""
    source = workdir / f"hash_points_{label}.m"
    result = workdir / f"hash_values_{label}.txt"
    source.write_text("{\n" + ",\n".join("{" + ",".join(point) + "}" for point in points) + "\n}\n")
    script = workdir / f"hash_points_{label}.wl"
    script.write_text(
        "points = Get[\"%s\"];\n"
        "stream = OpenWrite[\"%s\"];\n"
        "WriteLine[stream, $Version];\n"
        "Scan[WriteLine[stream, ToString[Hash[#]]] &, points];\n"
        "Close[stream];\n" % (source, result)
    )
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_THREAD_LIMIT="1", KMP_BLOCKTIME="0")
    subprocess.run([kernel, "-noinit", "-noprompt", "-script", str(script)], check=True, env=env, timeout=1800)
    lines = result.read_text().split("\n")
    version, values = lines[0], [line for line in lines[1:] if line]
    if len(values) != len(points) or not all(value.isdigit() for value in values):
        raise SystemExit(f"kernel returned {len(values)} hashes for {len(points)} points ({label})")
    return version, values


def derive(original, target, edits, diff_path, label_from, label_to):
    """Apply exact-string edits and write the unified diff.

    Every 'old' text must occur exactly once in the ORIGINAL file and the edited regions must not overlap;
    the derived text is spliced together from the original, so an edit never acts on another edit's output.
    """
    source = original.read_text()
    spans = []
    for edit in edits:
        count = source.count(edit["old"])
        if count != 1:
            raise SystemExit(f"edit {edit['id']} of {original.name}: anchor found {count} times, expected 1")
        start = source.index(edit["old"])
        spans.append((start, start + len(edit["old"]), edit["new"], edit["id"]))
    spans.sort()
    pieces, position = [], 0
    for start, end, new, edit_id in spans:
        if start < position:
            raise SystemExit(f"edit {edit_id} of {original.name} overlaps the previous edit")
        pieces.extend((source[position:start], new))
        position = end
    pieces.append(source[position:])
    text = "".join(pieces)
    target.write_text(text)
    diff = "".join(
        difflib.unified_diff(
            original.read_text().splitlines(keepends=True), text.splitlines(keepends=True), label_from, label_to
        )
    )
    diff_path.write_text(diff)
    return diff


def build_ew(args, runtree, manifest):
    ew = runtree / "ew"
    for name in ("ExpCan4_Reg.wl", "expew.wls", "expewmi.m", "expew_fifo.wls", "expewmi_fifo.m", "FFlist.mx", "FFlist.txt"):
        verified_copy(args.old_root / EW_DIR / name, ew / name, SHA256[f"{EW_DIR}/{name}"])
    derive(ew / "expew_fifo.wls", ew / "expew_persistent.wls", old_code_edits.EXPEW_PERSISTENT,
           ew / "expew_persistent.diff", "expew_fifo.wls (original)", "expew_persistent.wls (derived)")
    derive(ew / "expewmi_fifo.m", ew / "expewmi_persistent.m", old_code_edits.EXPEWMI_PERSISTENT,
           ew / "expewmi_persistent.diff", "expewmi_fifo.m (original)", "expewmi_persistent.m (derived)")

    manifest["ew"] = {"families": {}}
    scratch = runtree / "setup_scratch"
    scratch.mkdir(exist_ok=True)
    for family in FAMILIES:
        started = time.time()
        source = args.grid / family
        target = ew / family
        for name in (f"atilde_{family}.txt", f"preCan_functions_{family}.txt"):
            verified_copy(source / name, target / name, GRID_SHA256[f"{family}/{name}"])
        listed, glued_total, per_list = [], 0, {}
        for region in ("", "W", "Z"):
            name = f"Exists_BClist_{family}_p{region}list.txt"
            if sha256(source / "Exists" / name) != GRID_SHA256[f"{family}/Exists/{name}"]:
                raise SystemExit(f"checksum mismatch for {source / 'Exists' / name}")
            points, glued = repair_exists(source / "Exists" / name, target / "Exists" / name)
            per_list[region or "default"] = {"points": len(points), "glued_lines_repaired": glued}
            glued_total += glued
            listed.extend(points)
        listed = list(dict.fromkeys(listed))

        # Map each stored point to its grid file by reading the head of every boundary file.
        grid_files, unreadable = {}, 0
        with os.scandir(source / "BClist") as entries:
            for entry in entries:
                if not (entry.is_file() and entry.name.startswith(f"BClist_{family}_p") and entry.name.endswith(".txt")):
                    continue
                point = stored_point(entry.path)
                if point is None:
                    unreadable += 1
                    continue
                if point in grid_files:
                    raise SystemExit(f"two boundary files store the point {point}")
                grid_files[point] = entry.name
        missing = [point for point in listed if point not in grid_files]
        usable = [point for point in listed if point in grid_files]
        version, hashes = kernel_hashes(args.kernel, usable, scratch, family)

        view = target / "BClist"
        if view.exists():
            shutil.rmtree(view)
        view.mkdir(parents=True)
        names = set()
        for point, value in zip(usable, hashes):
            name = f"BClist_{family}_p{value}.txt"
            if name in names:
                raise SystemExit(f"hash collision in the view of {family}: {name}")
            names.add(name)
            os.symlink(source / "BClist" / grid_files[point], view / name)
        manifest["ew"]["families"][family] = {
            "grid_source": str(source),
            "boundary_files_in_grid": len(grid_files),
            "boundary_files_unreadable": unreadable,
            "listed_points": len(listed),
            "listed_points_without_file": len(missing),
            "unlisted_files_not_linked": len(set(grid_files) - set(listed)),
            "links_created": len(names),
            "exists_lists": per_list,
            "glued_lines_repaired": glued_total,
            "seconds": round(time.time() - started, 1),
        }
        manifest["hash_version"] = version
        print(f"{family}: {len(names)} links, {glued_total} glued lines repaired, "
              f"{len(set(grid_files) - set(listed))} unlisted files left out, {len(missing)} listed points without file")


def build_hj1l(args, runtree, manifest):
    hj = runtree / "hj1l"
    source = args.old_root / HJ1L_DIR
    for name in ("ExpCan3_Resc.m", "exphj1l.wls", "FFlist_HJ1L.txt"):
        verified_copy(source / name, hj / name, SHA256[f"{HJ1L_DIR}/{name}"])
    for name in ("HJ1L.m", "atilde_HJ1L.txt", "preCan_functions_HJ1L.txt"):
        verified_copy(source / "HJ1L" / name, hj / "HJ1L" / name, SHA256[f"{HJ1L_DIR}/HJ1L/{name}"])
    derive(hj / "exphj1l.wls", hj / "exphj1l_persistent.wls", old_code_edits.EXPHJ1L_PERSISTENT,
           hj / "exphj1l_persistent.diff", "exphj1l.wls (original)", "exphj1l_persistent.wls (derived)")
    derive(hj / "HJ1L" / "HJ1L.m", hj / "HJ1L" / "HJ1L_persistent.m", old_code_edits.HJ1L_PERSISTENT,
           hj / "HJ1L_persistent.diff", "HJ1L/HJ1L.m (original)", "HJ1L/HJ1L_persistent.m (derived)")

    exists_name = "Exists_BClist_HJ1L_plist.txt"
    if sha256(source / "HJ1L" / "Exists" / exists_name) != SHA256[f"{HJ1L_DIR}/HJ1L/Exists/{exists_name}"]:
        raise SystemExit("checksum mismatch for the HJ1L Exists list")
    listed, glued = repair_exists(source / "HJ1L" / "Exists" / exists_name, hj / "HJ1L" / "Exists" / exists_name)
    listed = list(dict.fromkeys(listed))
    grid_files = {}
    for path in sorted((source / "HJ1L" / "BClist").glob("BClist_HJ1L_p*.txt")):
        point = stored_point(path)
        if point is not None:
            grid_files[point] = path
    usable = [point for point in listed if point in grid_files]
    scratch = runtree / "setup_scratch"
    scratch.mkdir(exist_ok=True)
    version, hashes = kernel_hashes(args.kernel, usable, scratch, "HJ1L")
    view = hj / "HJ1L" / "BClist"
    if view.exists():
        shutil.rmtree(view)
    view.mkdir(parents=True)
    for point, value in zip(usable, hashes):
        shutil.copyfile(grid_files[point], view / f"BClist_HJ1L_p{value}.txt")
    manifest["hj1l"] = {
        "boundary_files_in_grid": len(grid_files),
        "listed_points": len(listed),
        "listed_points_without_file": len(listed) - len(usable),
        "unlisted_files_not_copied": len(set(grid_files) - set(listed)),
        "files_copied": len(usable),
        "glued_lines_repaired": glued,
    }
    if version != manifest.get("hash_version", version):
        raise SystemExit("the kernel version changed during the setup")
    manifest["hash_version"] = version
    print(f"HJ1L: {len(usable)} boundary files re-keyed, {len(set(grid_files) - set(listed))} unlisted files left out")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--old-root", type=pathlib.Path, default=OLD_DEFAULT, help="unpacked old plugin (read-only)")
    parser.add_argument("--grid", type=pathlib.Path, default=GRID_DEFAULT,
                        help="directory holding Planar_EW1/ and NP_EW1/ (read-only; only linked to)")
    parser.add_argument("--runtree", type=pathlib.Path, default=RUNTREE_DEFAULT, help="directory to create")
    parser.add_argument("--kernel", default=os.environ.get("WOLFRAM_KERNEL"), help="WolframKernel executable")
    parser.add_argument("--only", choices=("ew", "hj1l", "scripts"), help="rebuild one part only")
    args = parser.parse_args()
    if not args.kernel:
        raise SystemExit("set WOLFRAM_KERNEL or pass --kernel")
    runtree = args.runtree.resolve()
    runtree.mkdir(parents=True, exist_ok=True)
    manifest_path = runtree / "manifest.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}
    manifest.update({"old_root": str(args.old_root), "grid": str(args.grid), "kernel": args.kernel,
                     "created": time.strftime("%Y-%m-%dT%H:%M:%S%z")})
    if args.only == "scripts":
        # Re-derive the persistent scripts only (after a change of old_code_edits.py).
        ew, hj = runtree / "ew", runtree / "hj1l"
        derive(ew / "expew_fifo.wls", ew / "expew_persistent.wls", old_code_edits.EXPEW_PERSISTENT,
               ew / "expew_persistent.diff", "expew_fifo.wls (original)", "expew_persistent.wls (derived)")
        derive(ew / "expewmi_fifo.m", ew / "expewmi_persistent.m", old_code_edits.EXPEWMI_PERSISTENT,
               ew / "expewmi_persistent.diff", "expewmi_fifo.m (original)", "expewmi_persistent.m (derived)")
        derive(hj / "exphj1l.wls", hj / "exphj1l_persistent.wls", old_code_edits.EXPHJ1L_PERSISTENT,
               hj / "exphj1l_persistent.diff", "exphj1l.wls (original)", "exphj1l_persistent.wls (derived)")
        derive(hj / "HJ1L" / "HJ1L.m", hj / "HJ1L" / "HJ1L_persistent.m", old_code_edits.HJ1L_PERSISTENT,
               hj / "HJ1L_persistent.diff", "HJ1L/HJ1L.m (original)", "HJ1L/HJ1L_persistent.m (derived)")
        print("persistent scripts re-derived")
    else:
        if args.only in (None, "ew"):
            build_ew(args, runtree, manifest)
        if args.only in (None, "hj1l"):
            build_hj1l(args, runtree, manifest)
    manifest["edits"] = {
        "expew_persistent.wls": [edit["id"] for edit in old_code_edits.EXPEW_PERSISTENT],
        "expewmi_persistent.m": [edit["id"] for edit in old_code_edits.EXPEWMI_PERSISTENT],
        "exphj1l_persistent.wls": [edit["id"] for edit in old_code_edits.EXPHJ1L_PERSISTENT],
        "HJ1L_persistent.m": [edit["id"] for edit in old_code_edits.HJ1L_PERSISTENT],
    }
    manifest_path.write_text(json.dumps(manifest, indent=1) + "\n")
    print(f"run tree ready: {runtree}")


if __name__ == "__main__":
    main()
