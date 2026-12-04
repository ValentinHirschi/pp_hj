# Point banks: the portable boundary-value cache of pp_hj

The two-loop mixed QCD-electroweak form factors are built from master integrals that
are transported, with RustFlow, from stored boundary values to the requested phase-space
point. A *point bank* is where those boundary values are kept: every verified result
can be inserted, and every later transport starts from the nearest stored point.

RustFlow has a binary cache of its own, but a file written by one build cannot be read
by another: it embeds digests of the RustFlow sources and of the whole dependency graph
of the host workspace, including the user's Cargo configuration. A point bank is
independent of the build. It names the canonical system it belongs to by its
mathematical fingerprint and stores every number as an exact binary rational, so it can
be downloaded, shared between users and machines, and kept across dependency updates.

This document specifies the file format (version 1), states the rules by which records
are stored, merged, searched and shared between processes, describes the two banks
derived from the grid of the old Mathematica implementation (the shipped bank, a thinned
subset embedded in the library, and the full grid, which is hosted separately), where a
computation finds its banks, and how banks grow during Monte Carlo runs. The Rust API is `pp_hj::cache`; the command-line
tool is `pp_hj_cache`.

## 1. Records

One record holds the values of all masters of one family at one point:

| field | content |
|---|---|
| family | planar (48 masters, 2 square roots) or non-planar (61 masters, 8 square roots) |
| point | `(s, t, b)` in units of `mV^2`, `b = mH^2/mV^2`, three exact rationals |
| root sheets | per registered square root: principal sheet or the opposite one |
| coefficients | `5 x N` complex numbers, the coefficients of `epsilon^0 .. epsilon^4` of each master |
| errors | `5 x N` non-negative real numbers, absolute error estimates |
| verified digits | `d` such that `error <= 10^-d * max(1, |value|)` for every coefficient |
| provenance | free text |

A crossing of the invariants is a different point. Two records are *at the same point*
when coordinates and root sheets agree; a bank keeps one record per point.

Numbers are binary floating-point values with an explicit precision in bits, as in MPFR.
They are stored exactly: sign, odd integer mantissa and binary exponent, plus the
precision. Reading a record back gives bit-for-bit what was inserted, with one
normalisation: all coefficient parts of a record are given the largest precision found
among them, which changes no value. Error estimates keep their individual precisions.
The sign of a zero is preserved.

## 2. File layout

All integers are little-endian. A file is

```text
header (128 bytes) | frame | frame | ... | footer frame | trailer (48 bytes)
```

A file holds records of one family. Its extension is `.pphj`.

### 2.1 Header

| offset | size | content |
|---:|---:|---|
| 0 | 8 | magic `PPHJBANK` |
| 8 | 4 | schema version, `1` |
| 12 | 1 | family: `1` planar, `2` non-planar |
| 13 | 1 | number of registered square roots (2 or 8) |
| 14 | 2 | number of masters (48 or 61) |
| 16 | 1 | number of epsilon orders (5) |
| 17 | 1 | flags, `0` |
| 18 | 2 | reserved, `0` |
| 20 | 2 | length of the fingerprint text (64) |
| 22 | 74 | mathematical fingerprint, ASCII, padded with zero bytes |
| 96 | 32 | BLAKE3 hash of bytes 0..96 |

The fingerprint is the string returned by RustFlow's
`HiggsJetIntegralSystem::mathematical_fingerprint`: a hash of the canonical systems,
the map to the physical integral families and the conventions (dimension, `+i0`,
integration measure, normalisation, ordering of the basis, root sheets). It is

- planar: `b77f8d97fadc07001ebf3cd87e68ed5338b40a4b0d58fb06a8636956fbd87dc8`
- non-planar: `ab5364501a91e2e7c0960f2f8b84fe14f039321153145e62e55c75ecc4521958`

A reader rejects a file whose magic, version, shape or header hash is wrong, and a file
whose fingerprint is not the one its own build expects for the declared family. If the
mathematics of a system ever changes, its fingerprint changes and old banks stop
loading instead of feeding values in another basis into a transport.

### 2.2 Frames

```text
kind (1 byte) | payload length (4 bytes) | payload | check (16 bytes)
```

`check` is the first 16 bytes of the BLAKE3 hash of kind, length and payload. Kinds:

- `0x01` provenance text: the payload is UTF-8 text. Records refer to their provenance
  by the first 8 bytes (as a little-endian integer) of the BLAKE3 hash of the bytes
  `pp_hj point bank provenance\0` followed by the text. The frame of a text precedes
  the first record that uses it. Records with the same provenance share one text.
- `0x02` record: the payload is specified in section 2.4. The check of a record frame
  is the content identity of the record.

A payload is at most 2^28 bytes.

### 2.3 Footer and trailer

```text
0xF0 | payload length (8 bytes) | payload
```

followed by the trailer

```text
offset of the footer frame (8 bytes) | BLAKE3(header, footer payload) (32 bytes) | PPHJEND\0
```

The footer payload is the table of contents:

```text
varint  number of provenance texts
  each: hash (8 bytes) | varint length | text
varint  number of record frames
  each: varint gap | varint payload length | check (16 bytes) | head
```

in file order, where `gap` is the distance from the end of the previous record frame
(from offset 128 for the first) to the start of this one, and `head` is

```text
point | root sheets | varint verified digits | provenance hash (8 bytes)
      | varint precision in bits | largest error (IEEE 754 binary64, an upper bound)
```

The footer makes loading cheap: header, trailer and footer are read and verified, and
nothing else. The payload of a record is read, and compared with the check recorded in
the verified footer, when the record is first needed. A full verification
(`pp_hj_cache verify`) reads every frame, recomputes every check, compares the footer
with the frames, decodes every record and re-checks its accuracy claim.

The frames are a self-describing log. A file is *sealed* when it ends with the trailer.
If the footer is missing because a writer was interrupted, the complete frames are
still there: `PointBank::load` then reads the file by scanning its frames from the
start (every complete frame with a correct check, up to the first damaged one or a
footer frame), the next `append` reseals it, and `pp_hj_cache recover` rebuilds a new
file from it. A sealed file whose footer or trailer is inconsistent is damaged and is
refused.

An *empty* file (0 bytes) declares nothing. Readers (`load`, `load_dir`, `recover`,
`default_banks`, `pp_hj_cache info`, `merge`) treat it as a bank without records and
report it (`LoadReport::empty`, with a note in `LoadReport::damage`); the next `append`
replaces it by a complete file. This version of the crate never leaves such a file (a
first append is created complete or not at all, section 3), but an interrupted first
append of an earlier version or `touch` can. `verify_file` refuses an empty file, and
`compact_file` has nothing to compact in it. A file shorter than a header but not empty
is damaged. As an input, an empty file adds nothing anywhere: `pp_hj_cache append`
ignores it when it infers the family of a new target (with only empty inputs it appends
nothing and leaves the target as it is; `--family` creates an empty bank file), and
`pp_hj_cache merge --output` of only empty files writes nothing, like `--output-dir`
(empty files together with record-less files of one family give an empty bank of that
family).

### 2.4 Record payload

```text
point            three rationals: s, t, b
root sheets      ceil(roots / 8) bytes; bit k set: root k+1 on the opposite sheet
varint           verified digits
8 bytes          provenance hash
varint           precision P of all coefficient parts, in bits
error section
  varint         number K of distinct error values, 1 <= K <= 5 N
  K entries      varint precision | zigzag exponent e | dyadic with exponent offset 0
  5 N indices    w bits each, [epsilon order][master]; w = 0, 1, 2, 4, 8, 16, 32 for
                 K <= 1, 2, 4, 16, 256, 65536, larger; packed from the least significant
                 bit for w < 8, little-endian otherwise
coefficient section
  zigzag         E0, the smallest binary exponent among the non-zero parts (0 if none)
  10 N dyadics   [epsilon order][master][real, imaginary], exponents relative to E0
```

Encodings:

- **varint**: unsigned LEB128, at most 64 bits, shortest form.
- **zigzag**: a signed integer `n` as the varint of `(n << 1) ^ (n >> 63)`.
- **rational**: varint `2 * bytes + sign` and the magnitude of the numerator in
  little-endian bytes, then varint `bytes` and the denominator. Lowest terms, positive
  denominator.
- **dyadic**: one tag byte. `0` is `+0`, `1` is `-0`. Otherwise the value is
  `(-1)^sign * m * 2^e` with an odd integer `m` of `n` bytes: tag `2 + 2 (n - 1) + sign`
  for `n <= 126`, or tag `254 + sign` followed by varint `n` for longer mantissas; then
  the varint of `e - E0` and the `n` bytes of `m`, little-endian.

Every choice is fixed: shortest varints, odd mantissas, lowest terms, error values
numbered in order of first use with none unused, `E0` exactly the minimum, padding bits
zero, no trailing bytes. A reader rejects anything else. The encoding of a record is
therefore unique, equal records have equal bytes, and files are reproducible.

Limits accepted by a reader: precision 2 to 2^20 bits, binary exponents up to 2^20 in
absolute value, coordinate integers up to 65,536 bytes.

### 2.5 Size

A coefficient part with a mantissa of `m` bytes takes `m + 2` bytes, a zero takes one.
With the conversion rule of section 5 a part of the old grid has a 14 to 16 byte
mantissa. Measured averages: 5,080 bytes per planar record and 6,833 bytes per
non-planar record of the old grid (about 91 kB and 124 kB as text), and 40 kB and 52 kB
for the native 415-bit seeds, whose error estimates differ for every coefficient and
are stored at 416 bits. `pp_hj::cache::compact_errors` rounds error estimates upward to
short mantissas for callers who prefer small records to exact error round trips.

## 3. Rules

**Merging.** At equal points the more accurate record is kept: more verified digits
win, then the smaller largest error, then the smaller record check. The last rule only
breaks exact ties and makes the result independent of the order of insertion. This rule
is applied on insert, when files are loaded on top of each other, and to repeated
points inside one file.

**Validation.** A record is accepted only if its shape matches the family, all numbers
are finite, errors are non-negative, it claims at most 4,096 verified digits
(`pp_hj::cache::MAX_VERIFIED_DIGITS`) and the accuracy claim holds for every
coefficient. The bound keeps the exact check cheap (it computes `10^digits`) and is far
above what any computation produces (native seeds carry 40 digits). A larger claim is
refused on insert (`Error::InvalidInput`) and treated as corruption in a file
(`Error::Cache`), in the footer as well as in the record.

**Loading.** `PointBank::load` reads the header and the footer under a *shared* lock of
the file (`flock`), so it never sees the intermediate state of an append. The file then
stays open without a lock, and a record payload is read and checked against the footer
when it is first needed; later appends do not disturb this, since they never touch
existing frames. A file that is not sealed (an append was killed) is read by scanning
its frames, and `LoadReport::damage` says what was found; an empty file is a bank
without records (section 2.3). A read past the end of a file (it was truncated after
loading) is an `Error::Cache`, as is every other inconsistency.

**Saving.** `PointBank::save` writes a new file: records ordered by `(s, t, b)` and
root sheets, provenance texts in order of first use, written to a temporary file with a
unique name (`<name>.tmp-<pid>-<counter>`, never picked up by `load_dir`, locked by its
writer), synced, and renamed over the target, after which the directory is synced: the
target is *atomically replaced* by a new file (a new inode). The new file gets the
permission bits of the file it replaces and, where the writer may set it (it is a member
of the group), its group; otherwise the file has the writer's group. Before the rename,
the existing target is locked exclusively, so an append in progress completes first.
Two banks with the same records produce byte-identical files.

**Appending.** `PointBank::append` adds to a file the records it lacks or holds less
accurately, under an *exclusive* lock held from before the footer is read until the new
footer is synced: the footer is removed, frames are written in its place, and a new
footer follows. Existing frames are never touched. If the file was replaced by a rename
while the appender waited for the lock (a concurrent `save` or `compact_file`), the
appender opens and locks the replacement instead. A file left unsealed by an earlier,
interrupted append is repaired first: it is cut after its last complete frame and
continued from there (`AppendReport::repaired`). A superseded record remains in the file
until the file is rewritten.

A file that does not exist yet is created complete or not at all. Every payload that
will be written is read and checked first, so a damaged source fails before anything is
created. The first version is then written to a temporary file (locked) and hard-linked
to the target name; the link fails if another process created the target in the
meantime, and the appender then appends to that file under its lock. At every moment the
target is therefore either missing or a complete sealed file, whenever the process is
killed; a killed first append leaves at most its temporary file (see *Temporary files*).
On a file system without hard links the target is created empty and locked, and the
temporary file is renamed over it; a kill between the two leaves an empty file, which
readers accept and the next append replaces. An existing empty file is replaced the
same way, under its lock (`AppendReport::repaired` says so).

**Compaction.** `PointBank::compact_file` rewrites a file without superseded records,
exactly as `save` would write its records, while holding the file's exclusive lock: the
file is atomically replaced by the compacted copy (a new inode with the old file's
permission bits and group, as for `save`), and appenders waiting for that lock continue
with the new file.

**Symbolic links and special files.** A bank path that is a symbolic link stands for the
file it points to, for readers and writers alike, provided the system lets this user follow
it: writers first ask the kernel (a `stat` of the path) and refuse with `Error::Io` a link
the kernel refuses to follow, for example under `fs.protected_symlinks` a link owned by
another user in a sticky, world-writable directory such as `/tmp`, so a planted link can
never make a writer overwrite the file it points to. Readers open the path and so read that
file; `append`, `save`, `compact_file` and `pp_hj_cache unpack` extend, create or replace
the file the link points to (following chains of links; a relative link target is
relative to the link's directory) and leave the link a link. Their temporary files go
next to that file, and `clean_temporaries` of the link looks there as well as next to
the link. A dangling link is therefore a bank file that does not exist yet: the first
append creates the link's target, complete or not at all, with a single link of its
first version. A link to an empty file has that file replaced by a complete one. (To
replace a link by a regular file, remove the link first.) Writers check the path before
they write anything and fail at once, without retrying: a chain of more than 40 links (a
loop) and anything that is not a regular file (a directory, FIFO, socket or device) are
an `Error::InvalidInput`, and a missing file whose directory does not exist (for a
dangling link: the directory of its target) is an `Error::Io` naming both. Readers refuse
a path that names no regular file with `Error::InvalidInput` before opening it, so a FIFO
cannot block them; `load_dir` and directory inputs of `pp_hj_cache` skip such entries.
An append that loses the race for a new file to another process (or finds that file
removed again) retries with the first version it already wrote, at the cost of a link.

**Locking summary.**

| operation | lock of the file | sees | without `flock` support |
|---|---|---|---|
| `load`, `load_family`, `load_eager`, `load_dir`, `default_banks` | shared, while the index (and, eager, the payloads) is read | a sealed state, or the complete frames of an unsealed file | reads unlocked, repeats a torn read, reports it |
| `verify_file`, `recover` | shared, for the whole check | a sealed state (`verify_file` refuses an unsealed file) | as `load` |
| `append` | exclusive, for the whole operation; follows renames | — | refused (`Error::Unsupported`), nothing written |
| `save` | exclusive on the file it replaces, for the rename | — | skips that lock |
| `compact_file` | exclusive, for the whole operation | — | refused (`Error::Unsupported`), nothing written |

Locks are advisory `flock` locks (Rust's `File::lock` and `File::lock_shared`). They
coordinate threads and processes on one machine and on file systems that implement
them (local disks, and NFSv4 or Lustre where `flock` is enabled). A process that dies
releases its locks; at worst it leaves an unsealed file, which the next reader scans and
the next writer repairs, or a temporary file. Linux NFS clients emulate `flock` with
whole-file `fcntl` locks, so there an exclusive lock needs a descriptor open for writing
and a shared lock one open for reading (otherwise `EBADF`). Every lock of this crate is
taken that way: shared locks by readers on read-only descriptors, exclusive locks by
writers and by the probe of `clean_temporaries` on descriptors open for writing (tested
with an `LD_PRELOAD` library that imposes these rules on `flock`).

**File systems without locks.** Some file systems refuse `flock` altogether: Lustre
mounted without `flock`/`localflock` and some FUSE file systems fail with `ENOSYS`, NFS
without a lock manager with `ENOLCK`, others with `EOPNOTSUPP` or `EINVAL`. Reading is
best effort there: `load`, `load_dir`, `default_banks`, `verify_file` and `recover` read
the file without a lock and say so (`LoadReport::unlocked`, `VerifyReport::unlocked`;
`pp_hj_cache` prints a warning). A read that overlaps an append can then see a
half-written state, but never accept one: the trailer must be present, the footer must
match its BLAKE3 digest, and every frame its check, so a torn read is a cache error or
looks unsealed. Such a read is repeated after 100 ms, and again after further pauses
for as long as the length of the file changed during the previous read and pause (a
writer at work), for up to 10 s; the last result is final. A file left unsealed by a
killed append does not change and is read twice; a load then reads its complete frames,
and `verify_file` refuses it, as with locks. Records are never misread, because appends never rewrite existing frames and
saves and compactions replace the file by a rename, which leaves an open file intact.
`save` skips the lock of the file it replaces (nobody can append on such a file system).
`append` and `compact_file` need the lock and fail with an `Error::Unsupported` that
names the file and the limitation, before anything is written; on such a file system
give each job its own file and merge the files afterwards (section 8). File systems
that silently ignore advisory locks cannot be detected; the same rule applies there.

**Temporary files.** A save, compaction or first append writes `<name>.tmp-<pid>-<n>`
next to the bank file `<name>`; `pp_hj_cache unpack` writes `<name>.unpack-<pid>`. A
process killed before its rename leaves this file behind (up to the size of the bank).
`PointBank::clean_temporaries(path)` removes such files when their process `<pid>` no
longer runs on this host (checked in `/proc`) and nobody holds them locked (every writer
locks its temporary file, which also protects writers on other hosts that share the
directory); otherwise they are kept and the reason is reported. The lock is probed on a
descriptor open for writing, as the `fcntl` emulation of NFS requires; a file the
cleaning user may not write is probed read-only, and where that probe is refused
(`EBADF`) the file is kept with that reason. Where the liveness of a process cannot be
told (no `/proc`), nothing is removed. `save` and `compact_file` clean the temporary
files of their bank before they write, a first append those of its target, and
`pp_hj_cache clean <files or directories>` does it on request (for a directory, the
temporary files of every `*.pphj` name in it).

**Chambers.** A boundary value can be transported along a straight path only inside a
region of constant sign of the invariants. The chamber of a point is the sign pattern
of `(s, t, u = b - s - t, b, 4 - b)`. For the non-planar family the sign of `4 - b + s`
is part of the chamber as well: it is the radicand of root 6, it vanishes inside the
physical region for the crossings whose first coordinate is negative, and a straight
path cannot cross it. A physical point with `0 < b < 4` therefore has its crossings in
three planar chambers and in up to five non-planar ones. `Chamber::of(family, point)`,
`Chamber::key_of(family, point)` (a 12-bit integer, two bits per sign: `sign + 1`, and
`3` in the sixth position for the planar family) and `PointBank::chamber_of` give this
classification; code outside the bank that groups points by chamber should use them.
The classification agrees sign for sign with `ew::germ::Chamber` (tested).
`Chamber::from_key(key)` returns a chamber exactly for the keys `key_of` can return
(218 of the 4,096 12-bit keys); impossible sign patterns, such as `b < 0` with
`4 - b < 0` or `s, t, u > 0` with `b <= 0`, give `None`.

**Searching.** A search returns records of the target's chamber only, in one of two
orders (`pp_hj::cache::Ranking`):

- `Euclidean`: by the Euclidean distance in `(s, t, b)`. Records of both bosons share a
  chamber, so a record of the other boson can come first when it is closer in `(s, t)`.
  On the shipped bank this happens for about a quarter of random W- and Z-ratio targets,
  on the full grid for about 18%.
- `MassRatioFirst`: by `|b - b_target|` first, then by the Euclidean distance in
  `(s, t)`. Every record with the target's exact `b` comes before every other record,
  and among other ratios the nearest comes first. This is the order in which transport
  sources should be tried: a transport that also moves `b` is much longer.

Ties go to the record with more verified digits, then to the smaller point and root
sheets, so the order never depends on how the bank was filled. A `SourceQuery` sets the
ranking, the number of records, a minimum number of verified digits, a maximum
`|b - b_target|` (`Some(0)` restricts to the target's own `b`) and, optionally, the root
sheets; `PointBank::nearest_ranked` returns the decoded records and
`nearest_ranked_info` their metadata with the exact squared distances in `(s, t, b)`.
The older `Query` (`nearest_query`, `nearest_info`) is the Euclidean ranking with
`same_b` meaning `max_delta_b = Some(0)`. A limit larger than the number of candidate
records (up to `usize::MAX`) returns all of them; nothing is allocated for the limit.

`BoundarySource::nearest(family, target, limit)` of a `PointBank`, the method the
electroweak transport calls, uses `MassRatioFirst`: a W query never gets a Z record first
when a W record exists in the chamber (tested on 1,000 W- and 1,000 Z-ratio targets per
family on a synthetic bank, the shipped bank and the full grid).

Implementation: per chamber and value of `b`, a double-precision k-d tree; groups are
visited in order of `|b - b_target|` and skipped once they cannot improve the result;
the search radius is widened by the rounding error of double-precision distances and the
candidates are ranked in exact rational arithmetic, so the result equals that of an
exhaustive exact search (tested for both rankings on 1,000 targets per family on a
synthetic bank and on the full grid). New records are searched linearly until
they exceed a quarter of their tree, which is then rebuilt.

**Concurrency within a process.** A bank is shared between threads. Queries take a
shared lock per family and decode records outside it; inserts encode outside the lock.

## 4. Stored precision

The format stores whatever precision a record has. What precision a record *should*
have is decided by whoever creates it:

- Native RustFlow seeds are stored as they are: 415 bits, 40 verified digits.
- Records of the old grid carry mantissas of 240 to 330 decimal digits, but the old
  solver certifies them only to its error estimate `delta`, between `6.5e-29` and
  `2.2e-26` for the physical points. They are stored on the binary grid `2^-q` with
  `q = 24 - floor(log2(delta))`, 24 binary digits (seven decimal digits) below the
  certified error; `q` is between 110 and 118 for the physical points. For values of
  order one this is a mantissa of about 114 bits. The floating-point precision of a
  record is 128 bits, or 192 bits in the 114 records where the largest value needs
  more than 128. The stored error is `delta + 2^-q` rounded upward, so the rounding is
  accounted for and amounts to less than `1e-7` of the error. A check against independent data supports the choice: at the 16 points
  where native 40-digit seeds exist, old and native values differ by at most `1.6e-28`,
  far above the rounding step of about `1e-35`.

  The grid also contains real or imaginary parts of magnitude `1e-100` to `1e-200`.
  They are remnants of the numerical `i0` prescription of the old solver, far below
  `delta`; on the grid they become zero while keeping the error `delta + 2^-q`.

## 5. The banks converted from the old grid

`pp_hj_cache convert-grid` reads a grid directory of the old implementation with a
pure-Rust parser (`pp_hj::cache::grid`) and writes a bank. The grid is only read. The two
banks it produces are the *full grid*, `planar-full.pphj` and `nonplanar-full.pphj`
(hosted, section 9):

```sh
pp_hj_cache convert-grid --family planar \
    --grid <grids>/Planar_EW1 --inventory hash_Planar_EW1.m \
    --output planar-full.pphj
pp_hj_cache convert-grid --family nonplanar \
    --grid <grids>/NP_EW1 --inventory hash_NP_EW1.m \
    --output nonplanar-full.pphj
```

The inventories `hash_<family>.m` list `{s, t, b} -> "hash"` for the files of each grid
directory.

Rules of the conversion:

- values and errors as in section 4; a coefficient written as the exact number `0` has
  error zero;
- verified digits: the largest `d` with `error <= 10^-d`, capped at 24 (every record of
  the grid reaches the cap);
- root sheets: a root whose radicand is `threshold - variable`, for a variable among
  `s`, `t`, `b`, `u` and a threshold of the old solver (`{0, 1}` for `s` and `t`,
  `{0, 1, 4}` for `b` and `u`), is on the opposite sheet when the variable exceeds the
  threshold; all other roots are principal. The radicands are those of
  `data/gg_hg/integral-systems.json`, held by the converter as a fixed table of their
  spellings with the rule each implies; a unit test checks the table against the file,
  and another test checks that the rule gives the sheets of `ew::germ` at 16,000 random
  points. For both families this reproduces the sheets recorded with RustFlow's
  reference points and native seeds;
- provenance names the grid, the list the point appears in and the conversion rule.

Irregularities of the grid and how they are handled:

| irregularity | handling |
|---|---|
| File names carry a Mathematica hash that cannot be recomputed | every file is keyed on the point stored inside it; with an inventory `{s,t,b} -> "hash"` the stored point must equal the listed one |
| Four lines of the `Exists` lists hold two points (non-planar W: 2, planar Z: 1, non-planar Z: 1) | points are parsed by their braces, not by lines; all 16,300 W and 16,296 Z points per family are read |
| 92 planar and 90 non-planar files (W mass ratio) are in no `Exists` list | converted; their provenance says so |
| The file of the origin `(0,0,0)` holds a symbolic boundary condition (logarithms, zeta values, multiple polylogarithms; `delta = 0`) | skipped and reported; it is the only file not converted. Only this file may be skipped: its stored point (and its inventory entry, if there is an inventory) must be the origin. A file with symbolic or unparsable entries anywhere else stops the conversion with an error naming the file |
| The Euclidean base points (planar `(-1/10, -1/25, -1/50)`, non-planar `(-1/10, -1/5, -1)`, `delta` of `1.5e-53` and `2.6e-36`) | converted (256 and 192 bits); they lie outside the physical chambers |
| One physical W point lacks its `(u,t,b)` and `(t,s,b)` files in the non-planar grid | the two existing non-planar files are converted; the point is never selected for a thinned bank |
| `*` and `I` separated by a line break; marks and digits broken by continuation lines; accuracy marks ``0``238.9`` | handled by the tokenizer |

Result (identical when the conversion is repeated):

| | planar | non-planar |
|---|---:|---:|
| grid files | 32,690 | 32,688 |
| records | 32,689 | 32,687 |
| W mass ratio `13074/5399` | 16,392 | 16,390 |
| Z mass ratio `14631/7775` | 16,296 | 16,296 |
| Euclidean base point | 1 | 1 |
| size of the text files | 2.92 GB | 3.95 GB |
| size of the bank | 169,015,847 B | 226,319,868 B |
| conversion, 12 threads | 8 s | 9 s |
| loading (index only) | 0.09 s | 0.10 s |
| loading with every payload read and checked | 1.1 s | 1.3 s |
| full verification | 11 s | 13 s |
| nearest query, search only | 20 us | 19 us |
| reading, checking and decoding one record | 0.17 ms | 0.26 ms |

Records per chamber:

| chamber | planar W | planar Z | non-planar W | non-planar Z |
|---|---:|---:|---:|---:|
| `s+ t- u-` | 8,196 | 8,148 | 8,196 | 8,148 |
| `s- t- u+`, `4-b+s > 0` | 4,098 | 4,074 | 2,928 | 3,180 |
| `s- t- u+`, `4-b+s < 0` | (same chamber) | | 1,169 | 894 |
| `s- t+ u-`, `4-b+s > 0` | 4,098 | 4,074 | 2,915 | 3,214 |
| `s- t+ u-`, `4-b+s < 0` | (same chamber) | | 1,182 | 860 |

These are 4,098 W and 4,074 Z physical points at their four crossings (one W point
incomplete in the non-planar grid). The two banks are too large to ship in the
repository; they are hosted as a gzip bundle (section 9), or can be produced locally
with the two commands above. `pp_hj::cache::grid::convert_grid` runs on the current
rayon pool (the global one has a thread per logical CPU); `convert_grid_with_threads`
takes an explicit thread count, which the command line passes (`--threads`).

## 6. The shipped bank

`data/cache/planar.pphj` and `data/cache/nonplanar.pphj` (14.9 MB together) are a
thinned subset of the converted grid plus the 16 native seeds of `data/seeds`.
`data/cache/MANIFEST.json` records sizes, checksums and the statistics below. They were
produced by

```sh
pp_hj_cache import-json data/seeds/boundaries.json.gz --output-dir seeds
pp_hj_cache thin --input planar-full.pphj nonplanar-full.pphj \
    --seeds seeds/seeds_planar.pphj seeds/seeds_nonplanar.pphj \
    --max-bytes 15000000 --output-dir data/cache --manifest data/cache/MANIFEST.json
```

**Unit of selection.** The form factors at a physical point `(s, t, u)` need each
family at the four crossings `(s,u,b)`, `(s,t,b)`, `(u,t,b)`, `(t,s,b)`. A point is
usable only if all of them are present, so the four records of both families are kept
or dropped together. The grid has 8,171 such complete groups.

**Rule.** Groups are chosen by farthest-point sampling in the variables
`(ln|t|, ln|u|)`. The radii of convergence of the series that transport a boundary
value are set by the distance to the singular surfaces `t = 0`, `u = 0` and `s = b`
(with `s - b = |t| + |u|`), so the cost of a transport grows with the logarithm of the
ratios of `|t|` and `|u|` between its end points, not with their Euclidean distance;
the grid spans nine orders of magnitude in `|t|`. Each step adds the group farthest
from all groups chosen so far. The resulting covering radius is at most twice the
optimum for the same number of groups, and the first `k` groups of a larger selection
are the selection of size `k`, so banks of different sizes are nested.

Distances are taken inside *cells*: same `b`, same signs of `4 - b + u` and
`4 - b + t`. These signs decide the non-planar chambers of the third and fourth
crossing, and a record on the other side is of no use as a starting point. Every cell
receives a group before any cell receives a second one. The groups of the native seeds
are selected first, and the seeds replace the old-grid records at their points. The
two Euclidean base points are kept.

**Result.** 294 of the 8,171 groups (153 W, 141 Z) in 8 cells: 1,177 records per
family. Every chamber populated in the full grid is populated in the shipped bank.
Distance in `(ln|t|, ln|u|)` from each of the 8,171 groups to the nearest shipped group
of its cell:

| median | 90% | 99% | maximum |
|---:|---:|---:|---:|
| 0.40 | 0.59 | 0.74 | 0.81 |

Every point of the old grid is thus within a factor `e^0.81 = 2.24` in `|t|` and in
`|u|` of a shipped point of its cell. In the Euclidean metric of the nearest search,
the distance from each grid record to the nearest shipped record of the same boson and
chamber, relative to the norm of `(s, t)`, has a median between 2% and 20% and a
maximum between 36% and 57%, depending on the chamber; `MANIFEST.json` lists the
absolute and relative distributions per chamber.

The non-planar crossing `(s,u,b)` is stored like the others. According to the reading
of the old form-factor expressions recorded for this project, they do not refer to
it; if the new projection confirms this, dropping that crossing would shrink the
non-planar file by a quarter.

**Loading.** The shipped bank is embedded in the library (section 7), and
`pp_hj::cache::default_banks` merges it with every bank of `$PP_HJ_CACHE_DIR`, so the
converted grid of section 5 only needs to be placed there.

**Thinning limits.** `thin::plan` (and `pp_hj_cache thin`) fails when the limits are too
tight to give every populated cell a group, since the thinned bank would lack starting
points in a chamber the input covers; `ThinOptions::allow_uncovered`
(`--allow-uncovered`) accepts that. The command also checks the size of its output
against `--max-bytes` before writing anything. `thin::coverage_with_threads` computes
the coverage statistics on a pool of a given size.

**Default masses.** The shipped records sit at `mH^2/mW^2 = 13074/5399` and
`mH^2/mZ^2 = 14631/7775`, the ratios of the old grid (`pp_hj::cache::grid::grid_b_w`
and `grid_b_z`). Parameters with exactly these ratios find starting points with the
same `b` first (section 3, ranking by mass ratio); any other ratio in `0 < b < 4` is in
the same chambers and finds the records of the nearer boson first, at a distance in `b`
(the electroweak engine evaluates at the exact ratio of the parameters and transports in
`b` as well).

## 7. Default banks and the embedded shipped bank

Every computation should obtain its bank from one function:

```rust
let defaults = pp_hj::cache::default_banks(&explicit_paths)?;   // explicit: &[PathBuf]
let bank: pp_hj::cache::PointBank = defaults.bank;              // defaults.sources: what was loaded
```

It merges, in this order:

1. every entry of `explicit_paths`: a bank file, or a directory whose `*.pphj` files
   are all loaded;
2. every `*.pphj` file of the grid directory (`pp_hj::grids::active_dir`: the directory
   named by the environment variable `PP_HJ_CACHE_DIR` if it is set and not empty, else
   the data directory `~/.local/share/pp_hj/grids` if it exists), then of its grown layer
   `grown/` (section 15). This is where the grid (`pp_hj grids fetch`) and the banks grown
   by earlier runs belong. A variable that is not a directory is an error;
3. the shipped bank embedded in the library.

All sources are merged with the rule of section 3, so at a point present in several of
them the more accurate record wins whatever the order (a grown 30-digit record replaces
the shipped 24-digit one; the shipped native seeds replace the records of the old grid at their
points). Files are loaded lazily and under a shared lock (without one, and reported,
where the file system has no locks, section 3), so banks that other processes are
appending to can be used. An empty file in one of the directories is a bank without
records, and temporary files of writers (`*.pphj.tmp-*`) are not `*.pphj` files, so
neither a killed job nor one in progress can make the lookup fail.
`pp_hj_cache defaults [paths] [--json]` prints what this lookup finds.

**Embedding.** The cargo feature `embedded-bank` (on by default) embeds
`data/cache/planar.pphj` and `data/cache/nonplanar.pphj` with `include_bytes!`;
`pp_hj::cache::embedded_files()` returns them and `load_embedded(&bank)` merges them
lazily and without copying (`PointBank::load_static`). The embedded files are those of
`data/cache` byte for byte (tested), and a copy of `pp_hj_cache` in another directory,
with `PP_HJ_CACHE_DIR` set to an empty directory, loads exactly the shipped records
while the source tree is physically hidden from it (an empty tmpfs mounted over the
repository root in a private mount namespace, `unshare -rm`; where that is unavailable,
`strace` checks that it opens no file of the source tree; tested). Without the
feature, `data/cache` of the source tree takes the place of the embedded bank when
there is no grid directory and that directory exists.

Banks can also be loaded from memory directly: `PointBank::load_bytes` (reads and checks
every record now and keeps a copy), `load_shared` (an `Arc<[u8]>`, lazy) and
`load_static` (a `&'static [u8]`, lazy, no copy); `PointBank::verify_bytes` checks a
buffer completely.

Measured (busy host, load average about 170, medians of 3 to 5 runs):

| | |
|---|---:|
| `pp_hj_cache` stripped, with / without the embedded bank | 40,449,352 / 25,560,392 B (+14,888,960 B, measured when the two files held 14,887,432 B; they now hold 14,887,600 B) |
| `default_banks(&[])`, embedded bank only | 4.5 ms |
| lazy load of the embedded bank (both families) | 3.5 ms |
| lazy load of the shipped files from disk | 3.0 ms planar, 2.4 ms non-planar |
| `default_banks` with the two files of the full grid in `PP_HJ_CACHE_DIR` | 145 ms |
| lazy load of a file of the full grid | 62 ms planar, 59 ms non-planar |
| eager load of a file of the full grid (every payload read and checked) | 0.82 s, 0.89 s |

## 8. Growing banks in Monte Carlo runs

A transport result can be inserted into the bank of a run (`BoundarySource::insert`)
and written to disk for later runs. With `grow_grid` (section 15) the calculator does this
itself: it appends its grown records to `<grid>/grown/grown_planar.pphj` and
`grown_nonplanar.pphj` at the end of every evaluation, the first workflow below. The
low-level workflows, for programs that manage bank files themselves:

- **One shared file per family**, for jobs on one machine or on a file system with
  working `flock` (section 3): every job calls
  `bank.append(Family::Planar, "$PP_HJ_CACHE_DIR/grown/grown_planar.pphj")` (and the same for
  the non-planar family) whenever it wants to persist new records. Appends are
  serialised by the lock, readers never see a partial file, and a job killed during an
  append leaves complete frames that the next reader scans and the next writer repairs.
  The first append creates the file complete or not at all: a job killed during it, or
  one whose source is damaged, leaves no file (at most a temporary file), so the other
  jobs and every later lookup are unaffected. Superseded records accumulate;
  `pp_hj_cache compact grown_planar.pphj` removes them while jobs keep running (the file
  is atomically replaced under the lock and keeps its permissions and group, so the
  jobs of other group members keep their access). On a file system without `flock`,
  `append` and `compact` refuse with an error that says so; use one file per job there.
- **One file per job**, which needs no locking at all: job `k` writes
  `job_k_planar.pphj` with `save` or `append`, and afterwards

  ```sh
  pp_hj_cache merge jobs/ --output-dir merged --prefix grown_      # every *.pphj of jobs/
  pp_hj_cache verify merged/grown_planar.pphj merged/grown_nonplanar.pphj
  mv merged/grown_*.pphj "$PP_HJ_CACHE_DIR"/grown/
  ```

  or, to fold job files into an existing shared file without rewriting it,
  `pp_hj_cache append --to "$PP_HJ_CACHE_DIR/grown/grown_planar.pphj" jobs/job_*_planar.pphj`.

Either way the result is deduplicated with the more accurate record at every point, and
merging the same records in any order gives byte-identical files. `append` refuses
inputs of the other family. Tested with six processes appending concurrently (twice
each) to one file while three others load and verify it, followed by merges of the
shared file, of the job files and of their directory (byte-identical results equal to
the in-process union) and a compaction of the shared file (byte-identical again); and
with appends killed with `SIGKILL` at eight moments of a 20 MB append, after which the
file loads, keeps all its earlier records, and is repaired by the next append; and with
60 first appends to a new file killed at random moments (none left an empty or partial
file; the directory loaded, merged and served as `PP_HJ_CACHE_DIR` after every kill).

**Recovery after killed jobs.** Nothing has to be done for the bank files: an unsealed
file is read by scanning and repaired by the next append, an empty file (left by an
earlier version) is read as empty and replaced by the next append. What a killed save,
compaction, first append or unpack can leave is a temporary file `<name>.tmp-<pid>-<n>`
or `<name>.unpack-<pid>`, up to the size of the bank. The next `save` or `compact` of
that bank removes it once its process is gone, and

```sh
pp_hj_cache clean "$PP_HJ_CACHE_DIR/grown"   # or individual bank files
```

removes the stale temporary files of every bank in a directory (section 3, *Temporary
files*). `pp_hj_cache recover damaged.pphj --output salvaged.pphj` remains for files
damaged in other ways (for instance a truncated copy).

## 9. The full grid

The two converted banks of section 5 (395 MB), the electroweak *full grid*, are part of
the official grid package (section 15). `data/cache/GRID_MANIFEST.json`, which the
package also holds, describes them: for each file the name, size and SHA-256 (also of a
gzip-compressed copy, the hosting of an earlier version), the family, the mathematical
fingerprint, the schema version, the record counts per boson and per number of verified
digits, the provenance texts with their counts, and the conversion (tool, commit, command,
source grid, parameters and statistics of the conversion).

| file | uncompressed | gzip -9 | xz -9 | zstd -19 |
|---|---:|---:|---:|---:|
| `planar-full.pphj` | 169,015,847 | 120,865,976 (71.5%) | 104,295,144 (61.7%) | 107,794,190 (63.8%) |
| `nonplanar-full.pphj` | 226,319,868 | 174,696,651 (77.2%) | 156,386,724 (69.1%) | 161,031,073 (71.2%) |
| both | 395,335,715 | 295,562,627 (74.8%) | 260,681,868 (65.9%) | 268,825,263 (68.0%) |
| decompression, planar / non-planar (median of 3) | | 0.65 s / 0.95 s | 3.35 s / 4.88 s | 0.27 s / 0.36 s |

The mantissas of exact dyadic numbers are close to random bits, so no method gains much.
`pp_hj_cache verify --manifest data/cache/GRID_MANIFEST.json planar-full.pphj
nonplanar-full.pphj` decodes every record and compares the files with the manifest
(`pp_hj_cache unpack` and `verify --manifest` also accept gzip-compressed copies). The
manifest is produced by

```sh
gzip -9 -n -c planar-full.pphj > planar-full.pphj.gz       # likewise non-planar
pp_hj_cache manifest --bank planar-full.pphj nonplanar-full.pphj \
    --compressed planar-full.pphj.gz nonplanar-full.pphj.gz \
    --conversion conversion_planar.json conversion_nonplanar.json \
    --description "..." --output data/cache/GRID_MANIFEST.json
```

which verifies each bank completely and checks that the compressed file decompresses to
it.

## 10. JSON seed bundle

`pp_hj_cache import-json` and `export-json` convert between banks and the bundle format
of `data/seeds` (schema `higgs-jet-supplied-boundaries-v1`: every number as
`[numerator, denominator, bits]`). The bundle fields without counterpart in a record
(label, mass, permutation, origin identity, the two digit counts) are carried in a
suffix ` [seed-bundle key=value; ...]` of the provenance text. Importing the shipped
bundle and exporting it again reproduces every record of the bundle, and importing the
export reproduces the bank files byte for byte.

## 11. Command-line tool

| command | purpose |
|---|---|
| `convert-grid` | convert a grid of the old implementation (`--threads`) |
| `info` | family, sizes, counts per boson and chamber, accuracy, provenance; whether the file is sealed |
| `merge` | combine files or directories of files into new files, one per family (empty files add nothing; only empty files: nothing is written) |
| `append` | add records of files of the same family to a file without rewriting it (locked; creates a missing file complete or not at all; repairs an unsealed or empty file; empty inputs add nothing; follows symbolic links) |
| `compact` | atomically replace files by copies without superseded records (locked; permissions and group kept) |
| `clean` | remove stale temporary files of killed writers next to bank files or in directories |
| `thin` | select complete crossing groups under a size, count or radius limit; refuses empty cells (`--allow-uncovered`) and checks `--max-bytes` before writing |
| `coverage` | distance statistics of a thinned bank relative to a full one (`--threads`) |
| `export-json`, `import-json` | conversion to and from the JSON seed bundle |
| `verify` | full integrity check (`--shallow`: checksums and index only); with `--manifest`, check downloaded files, compressed or not, against a download manifest |
| `manifest` | write a download manifest for banks and their gzip copies |
| `unpack` | check downloaded gzip files against a manifest and decompress them into place |
| `defaults` | show what `default_banks` loads (explicit paths, `$PP_HJ_CACHE_DIR`, embedded bank) |
| `recover` | salvage the complete frames of a damaged file into a new file |
| `nearest` | list the records nearest to a point (mass ratio first; `--euclidean`) |
| `bench` | time loading and queries of files and of the embedded bank (`--embedded`) |

Messages go to standard output; a closed pipe (as with `| head`) ends the program with
exit status 0. Errors go to standard error with exit status 1; warnings about unsealed
files that were read by scanning, empty files and files read without a lock (by `info`,
`verify`, `defaults`, `merge`, `append` and `recover`) go to standard error as well.

## 12. Tests

```sh
cargo test --release -p pp_hj -j 16 --lib cache
cargo test --release -p pp_hj -j 16 --test cache_bank --test cache_grid \
    --test cache_robustness --test cache_ranking --test cache_cli --test cache_recovery \
    --test cache_edges
```

- `cache_bank`: encodings, bit-exact round trips, determinism, appending, rejection of
  damaged and wrong-family files, loading of truncated files by scanning, recovery, the
  equality of both rankings with an exhaustive exact search (1,000 targets per family),
  concurrent inserts and queries, thinning, the JSON bundle and the shipped bank.
- `cache_grid`: a small grid directory in the syntax of the old implementation, the
  stored precision, the rule that only the origin file may be skipped, and the thread
  count of the conversion.
- `cache_robustness`: loads and verifications racing with appends (no failure; without
  the shared lock 143 of 9,327 failed), reads past the end, concurrent saves to one
  path, interrupted appends and their repair, compaction with concurrent appends, the
  bound on verified digits, thinning that would leave cells empty, the thread count of
  the coverage, the root-sheet rule against `ew::germ`, banks in memory, the embedded
  bank against `data/cache`, and `default_banks` with explicit paths.
- `cache_ranking`: the ranking by mass ratio on 1,000 W- and 1,000 Z-ratio targets per
  family (synthetic and shipped bank), ratios between the bosons, `max_delta_b`, minimum
  digits, the check_sa point, and the chamber key against `ew::germ::Chamber`.
- `cache_cli`, which runs `pp_hj_cache` in separate processes: closed pipe, family
  checks of `append`, the checks of `thin` before writing, concurrent appends from six
  processes with loaders and a final merge and compaction, appends killed with
  `SIGKILL`, the embedded bank in a copied program with the source tree hidden by
  `unshare -rm` (`strace` as the fallback; the output names the method), the lookup
  order through `PP_HJ_CACHE_DIR`, the hosting-bundle round trip, and
  `GRID_MANIFEST.json`.
- `cache_recovery`: empty files as banks without records (every reader, the CLI, and
  their replacement by `append`), first appends that fail on a damaged source or are
  killed at 60 random moments (no file or a complete one; loads, merges and
  `PP_HJ_CACHE_DIR` lookups keep working; `clean` removes the leftovers), reads,
  saves, appends and compactions on a file system without `flock` (simulated with an
  `LD_PRELOAD` library built with `cc`, skipped with a message without one), including
  unlocked readers during concurrent appends, permissions and group kept by `save` and
  `compact`, stale temporary files, manifest entry names, huge query limits, and the
  realizable chamber keys.
- `cache_edges`: symbolic links through every writer (a dangling link, also through a
  chain of two links, gets its target created with one link of the first version; a link
  to an empty file keeps pointing to the now complete file; appends, compactions, saves,
  merges and unpacks through links change the file pointed to; stale temporary files
  are cleaned next to it; loops and links into missing directories fail at once), paths
  that name a directory or a FIFO (refused by writers and readers without blocking),
  empty inputs of `append` and `merge`, stale temporary files where `flock` is emulated
  with `fcntl` locks as on NFS (an `LD_PRELOAD` library), and the warning of `recover`
  without locks. Every test of this file fails on the code before it.

Further tests need inputs that are not in the repository and are ignored by default: the
parser against the 16 records of RustFlow's `fixtures/gg-hg/full-systems.json` (all 100
stored digits), the set of converted points against the inventory of the old grid, the
converted records against the native seeds, both rankings against exhaustive search on
the full banks, the coverage of the full grid by the shipped bank, the ranking by mass
ratio on the full grid, and the hosted files against `GRID_MANIFEST.json`.

```sh
PPHJ_GRID_DIR=<dir with Planar_EW1 and NP_EW1> \
PPHJ_GRID_INVENTORY=<dir with hash_Planar_EW1.m and hash_NP_EW1.m> \
PPHJ_RUSTFLOW_FIXTURE=<RustFlow>/fixtures/gg-hg/full-systems.json \
PPHJ_FULL_GRID=<dir with planar-full.pphj and nonplanar-full.pphj> \
PPHJ_HOSTING_DIR=<dir with planar-full.pphj.gz and nonplanar-full.pphj.gz> \
cargo test --release -p pp_hj -j 16 --test cache_bank --test cache_grid \
    --test cache_ranking --test cache_cli --test cache_robustness --test cache_recovery \
    --test cache_edges -- --include-ignored
```

## 13. Versioning

The schema version covers the layout and the encodings of this document. A reader
accepts exactly the versions it knows; version 1 readers reject everything else. The
flags byte and the reserved bytes of the header are zero in version 1.

## 14. Schema version 2: banks of any family (the QCD masters)

Version 1 is tied to the two electroweak families: three coordinates `(s, t, b)`, the
orders `eps^0..eps^4`, the electroweak chambers. The pure-QCD masters (the one- and
two-loop bases of the `linlo_pp_hj` plugin) need six orders `eps^0..eps^5`, 447 masters and
35 roots, so their banks use version 2. Version 2 keeps the frames, the footer and trailer,
the number encodings and every integrity check of version 1 (sections 2.2-2.4) and makes
the shape a property of the family. The Rust API is `pp_hj::cache::v2`; the command-line
tool is `pp_hj_cache qcd`. Version-1 files and code are unchanged; a version-1 reader
refuses a version-2 file by its schema number when asked to load it. The QCD banks belong
in `<grid>/qcd/` (`pp_hj::masters::banks::default_bank_dirs`, which falls back to the
shipped subset in `data/cache/qcd/` of the source tree and then, in a build with the cargo
feature `embedded-qcd-bank`, to the copy of that subset inside the library) and the grown
ones in `<grid>/grown/qcd/` (section 15);
a version-2 file found in a directory that `PointBank::load_dir` reads (such as the grid
directory itself) is skipped with a note
(`PointBank::load_dir_noting`, `DefaultBanks::skipped`, `pp_hj_cache defaults`), so a
misplaced download does not stop the electroweak banks from loading.

### 14.1 Header

| offset | size | content |
|---:|---:|---|
| 0 | 8 | magic `PPHJBANK` |
| 8 | 4 | schema version, `2` |
| 12 | 2 | family code (registry below) |
| 14 | 1 | number of coordinates |
| 15 | 1 | number of registered square roots |
| 16 | 2 | number of masters |
| 18 | 1 | leading power of `eps` (signed) |
| 19 | 1 | number of `eps` orders |
| 20 | 2 | length of the fingerprint text (at most 64) |
| 22 | 64 | mathematical fingerprint, ASCII, padded with zero bytes |
| 86 | 8 | identity of the cell polynomials: the first 8 bytes of their fingerprint |
| 94 | 1 | reserved, `0` |
| 95 | 1 | number of cell polynomials |
| 96 | 32 | BLAKE3 hash of bytes 0..96 |

Family registry:

| code | family | coordinates | roots | masters | orders | cell polynomials | fingerprint |
|---:|---|---|---:|---:|---|---:|---|
| 1, 2 | planar, non-planar electroweak | reserved: version 1 | | | | | |
| 16 | `qcd-1l`, one-loop basis `1LCombined` | `pp4, s, t` | 11 | 14 | `eps^0..eps^5` | 14 | `a2ee236a5747a9b64458485c7c7ff0559e0a5c298adaf1be5c0e600a03d218d6` |
| 17 | `qcd-2l`, two-loop basis `2LCombined` | `pp4, s, t` | 35 | 447 | `eps^0..eps^5` | 56 | `6a32a113bdab4f7a02abc084baa02f6082fe0013e1487c671bac4332ae86cf6c` |

The coordinates are in units of the loop mass squared: `pp4 = mH^2/m^2`, `s/m^2`,
`t/m^2`. The fingerprint is that of the shipped differential-equation system
(`data/qcd/systems/README.md`), so a bank stops loading if the mathematics of its system
changes. The cell polynomials are the factors of the system's singular set
(`data/qcd/systems/{1l,2l}-singular.json`, section 14.2), identified by the first 8 bytes
of its fingerprint: `bc6c251f00abc31c` (one loop, full fingerprint
`bc6c251f00abc31c2a8c79907c804c518f9707cfc61949cd97414551bb214eac`) and `cd1e800c100811d3`
(two loops, `cd1e800c100811d3b8bb4ec0cd1b37e512f442e5c5a2435dd19484a834070df4`). A
reader rejects a header whose shape, code, fingerprint or cell polynomials differ from its
own build's (a bank with other cells must be converted again).

### 14.2 Record payload

```text
point            C rationals (C = number of coordinates), in the order of the layout
root sheets      ceil(R / 8) bytes; bit k set: root k+1 on the sheet opposite to the principal one
cell             ceil(2 P / 8) bytes; two bits per cell polynomial: its sign + 1 (3 is invalid)
varint           verified digits
8 bytes          provenance hash
varint           precision of all coefficient parts, in bits
error section    as in version 1, with O x N entries [order][master]
coefficient section  as in version 1, with 2 O N dyadics [order][master][real, imaginary]
```

with `R` roots, `P` cell polynomials, `O` orders and `N` masters. Unused bits are zero.

The *cell* of a QCD record holds the signs, at the point, of the factors of the system's
singular set (`pp_hj::masters::singular`), in the order of
`data/qcd/systems/{1l,2l}-singular.json`: the distinct irreducible factors of every
denominator of the matrices `A_v^(k)` and of every radicand, 14 for the one-loop system
(13 in denominators) and 56 for the two-loop system (50 in denominators). The plugin's 35
`+i0` prescription polynomials are the radicands and miss denominator factors that vanish
inside the physical region, so they are not used. Records in different cells cannot be
joined by a real path that avoids the singular set; records in the same cell are only
candidates: `pp_hj::masters::singular::select_source` admits a source only after an exact
test of the straight segment against every factor (no zero at either end or inside, by
Sturm sequences in rational arithmetic), and falls back to two straight segments through a
waypoint of the same cell. A target whose cell holds no record can be reached only along a
path through complex kinematics: `select_source` then plans one from a nearby record
(`pp_hj::masters::singular::complex_path`, each locus in between passed on the side of its
`+i0` prescription), or the error names the loci in between.
`pp_hj_cache qcd cells` counts the records per cell (section 14.4).

The root sheets of the grid's records are all principal: at a real point, the plugin's
`+i0` continuation of every radicand is the principal branch.

The footer's record heads are `point | root sheets | cell | verified digits | provenance
hash | precision | largest error (binary64, upper bound)`. Everything else (frames,
provenance texts, footer, trailer, uniqueness rules of the encodings) is as in
section 2.

### 14.3 Writing and reading

`v2::Writer` writes a new file sequentially to `<name>.<ext>.tmp-<pid>`, refuses a second
record at the same point and root sheets, and renames the file into place once footer and
trailer are written and synced. `v2::BankFile::open` reads header, trailer and footer and
verifies them; a record's payload is read, checked against the footer and decoded when it
is requested (`record`, `payload`); `verify` reads every frame in order and re-checks every
accuracy claim, and checks that the frames fill the file from the header to the footer
exactly (record frames of the index, and provenance frames of texts the footer lists, each
once and before its first record) and that every text of the footer has its frame.
`candidates(target, cell)` orders the records of the target's mass ratio (and cell) by a
logarithmic distance; it does not test segments. Appending, merging and locking
(section 3) are not implemented for version 2: the QCD banks are written once by the
converter.

### 14.4 The QCD banks

`pp_hj_cache qcd import-grid` converts the `DataPoints` of the plugin's grid (one system and
one mass per call) into one bank file, records sorted by `(s, t)`. The accuracy model is
described in `pp_hj::masters::banks`: every coefficient of a master gets the error
`rho * max_k |c_(i,k)|` with `rho` ten times the largest error, relative to its master's
largest coefficient, that the plugin's solver estimated for the 24 skeleton records of the
same system and mass; precision marks only ever raise it. Values are rounded 24 bits below
that error, and the stored error `2^E (1 + 2^-24)` covers the rounding. A value below half
a rounding step is stored as zero with its non-zero error (about 100 coefficients per
two-loop record, of about `1e-250`, `1e-165` or `1e-50..1e-30` relative to their master's
largest coefficient, many with 90-100-digit precision marks; none in the one-loop banks):
like every stored value it states `|value| <= error`, not that the value vanishes. Exact
numbers of the grid (the exact zeros) stay exact with error zero.
`pp_hj_cache qcd check-grid` compares records with their source files: every part within
half a rounding step, every exact zero kept. A transport carries these errors, coefficient
by coefficient, through its propagators to the destination and adds its own
(`pp_hj::masters::engine`, "Errors of transported vectors"): the transported vectors keep
the errors of their sources, amplified as the differential equations amplify them.

| file | records | size | `rho` | verified digits | cells (records per cell) |
|---|---:|---:|---|---|---|
| `qcd-1l-top.pphj` | 41,800 | 60.5 MB | 7.39e-23 | 19-21 | 2 (1,606 below and 40,194 above `s = 4 MT^2`) |
| `qcd-1l-bottom.pphj` | 41,800 | 72.3 MB | 3.08e-24 | 20-21 | 1 |
| `qcd-2l-top.pphj` | 41,800 | 1.64 GB | 4.56e-25 | 17-22 | 50 (1 to 9,362) |
| `qcd-2l-bottom.pphj` | 41,800 | 1.72 GB | 1.83e-20 | 11-15 | 4 (9,500 or 11,400: the sides of `z = 1/2` and `z = (3 -+ sqrt 3)/6`) |

The loci between the cells are listed in `pp_hj::masters::singular` (`t = u`,
`z = (3 -+ sqrt 3)/6`, the top threshold, and for the top mass three pairs of lines of
constant `t` and `u`); `pp_hj_cache qcd cells --scan ENERGIES,ANGLES` lists the records per
cell and the cells of a fine scan of the physical region that hold no record. Such cells
exist below the grid's lowest energy, `sqrt(s) = 129 GeV` (for the two-loop top system where
`z > 0.79` and `t > -545 GeV^2`, or `z < 0.21` and `u > -545 GeV^2`: below `sqrt(s)` =
127.2-127.7 GeV, depending on `z`), and in thin slivers just above the top threshold at the edge
angles; two of the slivers reach into the grid's range (`sqrt(s)` from 346.11 to 346.90 GeV
at `z < 0.00524` and `z > 0.99476`; a 4000 x 400 scan is too coarse to see them), and beyond
the grid's angles also for the two-loop bottom system (at 1 TeV, for example, at
`z = 0.001` and `z = 0.999`); a target there gets an error naming the locus instead of a
source.

They are part of the official grid package (section 15) with `QCD_MANIFEST.json`
(`pp_hj_cache qcd package` writes it), installed into `<grid>/qcd/`; `data/cache/qcd/` ships a
subset around the validation point, the corner `sqrt(s) = 129 GeV`, a high-energy line and
both sides of the two-loop loci and of the top threshold, for the tests. The converted data
are released under the BSD Zero Clause License (0BSD), like pp_hj's code; the manifest's
`licence` field says so and asks, as a courtesy, to cite the boundary conditions they are
derived from ("LINLO_pp_hj_boundary_conditions", V. Hirschi, v1.0, 2022, UCLouvain
Dataverse, doi:10.14428/DVN/046TAO) and R. Bonciani et al., arXiv:2206.10490.

## 15. The grid: archives, manifests and the grown layer

The module `pp_hj::grids` (command line `pp_hj grids`, Python `pp_hj.grids`) installs,
checks, grows and packs the grid; DOCUMENTATION.md, "The grid", describes its use. This
section specifies the files.

### 15.1 The grid directory

The grid directory is `$PP_HJ_CACHE_DIR` if set and not empty, else the data directory
`$XDG_DATA_HOME/pp_hj/grids` (an absolute `XDG_DATA_HOME`; else
`$HOME/.local/share/pp_hj/grids`) when it exists (`pp_hj::grids::active_dir`; `fetch`
creates it, `pp_hj::grids::default_dir`). It holds

* the **base layer**: the files of the installed archive, every one listed in its
  `SHA256SUMS` (`<sha256>  <path>` per line, paths relative to the grid directory);
* the **grown layer** `grown/` (section 15.4);
* the work directory `.pp_hj-grids/` of `fetch` and `install`: `download/` (the archive,
  `<name>.part` while it downloads; `curl --continue-at -` resumes it), `staging/` (the
  extracted files), `commit.json` (the journal, below) and `lock` (one installation at a
  time).

The **identity** of a base layer is the SHA-256 of its `SHA256SUMS` file
(`pp_hj::grids::grid_digest`): the official package has
`94e8a4ff4827cea26af0e8711300ac12d489bad0ed3403c2bf7f60ec13f35bd9`, whether it was installed
by `fetch` or unpacked by hand. A base layer with another digest is *enhanced* when it has
a manifest `PP_HJ_GRID.json` (section 15.3), *unidentified* otherwise.

**Installation.** Archives and URLs are untrusted. `fetch` and `install` download only
`https://` and `http://` URLs (curl with `--proto =https,http`, the URL after `--`) into
`download/<16 hex digits of the URL's SHA-256>-<file name>`, so that two URLs never share a
download, and delete a download whose installation fails. They check the archive (size and
SHA-256: the official identity compiled into pp_hj, `pp_hj::grids::OFFICIAL`, or the
`--sha256` given), then extract it into `staging/`. Every entry is checked before anything of
it is written (`pp_hj::grids::layout`): it must belong to the layout of a grid (section
15.2), no two names may differ only in case, at most 64 entries, at most 1 MiB per metadata
file and 4 GiB per bank, 16 GiB in all, a zstd window of at most 128 MiB; once `SHA256SUMS`
and `PP_HJ_GRID.json` were read (they precede the banks in a packed archive) every later file
must be listed, with the size the manifest gives. Every file is hashed as it is written, and
`SHA256SUMS` must list exactly the extracted files with their digests (for the official
package every file must be the official one; for a packed grid the manifest must describe
every bank: size, SHA-256, family, mass, records). Every bank that is not an official file
(by size and SHA-256) is then decoded record by record: frame checks, the index against the
payloads, the shape and the accuracy claim of every record; a QCD bank must have this
build's layout of its slot's system, every record at its slot's mass ratio and on the
principal root sheets (grown QCD banks also at the grid's standard of accuracy); an
electroweak bank must be of its slot's family, one record per point. Empty banks and archives
without banks are refused.

A full grid is then put into place under the commit lock (`.pp_hj-grids/commit.lock`,
exclusive): nothing may be in the way (a directory where a file goes, or the reverse); the
journal `commit.json` (`{"files": [...], "previous": [...]}`) is written; the previous base
layer's files (from its `SHA256SUMS`, with `SHA256SUMS` itself first) are moved into
`previous/`, the new files moved in (`SHA256SUMS` last), the journal removed. An error during
the moves puts everything back; a crash leaves the journal, and the next installation
finishes the moves. Readers (`pp_hj::cache::default_banks`, the QCD engine) refuse a grid
whose journal is there and hold the commit lock shared while they open its banks, so they
never open a grid in the middle of a switch. `installed.json` records the identity of what
was installed, which `verify` compares with the grid's `SHA256SUMS`. An overlay is merged
into the grown layer instead (section 15.4). Installations need file locks (they are refused
on a file system without them), one at a time per grid.

### 15.2 Archives

An archive is a zstd-compressed POSIX tar file (GNU headers) with one top directory, the
archive's name: `pp_hj-grids-v1/` for the official package. Readers accept only
directories and regular files with plain relative paths (letters, digits, `-`, `_`, `.`,
`+`; no component that starts with `.`) under that directory, each at most once and no two
differing only in case, in the layout of a grid: the directories `qcd`, `grown`,
`grown/qcd`; the files `SHA256SUMS`, `README.txt`, `PP_HJ_GRID.json`, `GRID_MANIFEST.json`,
`qcd/QCD_MANIFEST.json`; electroweak banks `planar.pphj`, `planar-<tag>.pphj`,
`nonplanar.pphj`, `nonplanar-<tag>.pphj` (lower-case tags); QCD banks
`qcd/<system>-<mass>.pphj`; and, in an overlay only, `grown/grown_<family>.pphj` and
`grown/qcd/<system>-<mass>.pphj`. Links, devices and anything else are refused. The zstd
window may be up to 128 MiB (that of the official package and of `pack`).

`pp_hj grids pack` writes archives deterministically: entries sorted by path (byte order;
directories as `name/`, each before its contents), modification time 2026-11-30 00:00 UTC
(1795996800), owner and group 0 without names, modes 0644 (files) and 0755 (directories),
zstd at the given level (12 by default) with a 128 MiB window, long-distance matching and
a content checksum, compressed by zstd's multithreaded engine, whose output does not depend
on the number of threads. The same files therefore give the same bytes. The archive is
written to a temporary file in its directory and renamed into place.

A **full** archive has the layout of the official package: the base layer's files, with
every bank that has grown records replaced by the merge of the base bank and the grown
records (section 15.4), bank files of families the base lacks added (`qcd/<system>-<mass>.pphj`,
`<family>-grown.pphj`), the base's `GRID_MANIFEST.json` and `qcd/QCD_MANIFEST.json` kept
only where their banks are unchanged, and a new `README.txt`, `PP_HJ_GRID.json` and
`SHA256SUMS` (sorted by path). An **overlay** (`--grown-only`) holds `grown/` with the grown
layer's records (`grown/grown_<family>.pphj`, `grown/qcd/<system>-<mass>.pphj`), and the same
three files.

### 15.3 The manifest `PP_HJ_GRID.json`

```json
{
  "schema": "pp_hj-grid-pack-v1",
  "kind": "full",
  "name": "my-grid",
  "description": "the 2 TeV scan",
  "author": "A. Name",
  "made_with": {"pp_hj": "0.1.0", "commit": "0123456789ab"},
  "base": {
    "name": "pp_hj-grids-v1",
    "official": true,
    "digest": "94e8a4ff4827cea26af0e8711300ac12d489bad0ed3403c2bf7f60ec13f35bd9",
    "archive_sha256": "bf0c5ee8ac782e5cb9b3f592c536d4aa0f0533b8ae28b6dc1f1fffd0039a35af"
  },
  "banks": [
    {"path": "qcd/qcd-2l-top.pphj", "family": "qcd-2l", "mass": "top", "records": 41812,
     "base_records": 41800, "added": 12, "bytes": 1640178000, "sha256": "..."}
  ],
  "grown": {"records": 12, "provenance": {"grown by pp_hj 0.1.0 (0123456789ab)": 12}}
}
```

* `kind`: `full` or `overlay`; `name`: the archive's name and top directory.
* `description`, `author`: free text given to `pack` (absent when not given; pp_hj puts no
  user or host name into an archive by itself).
* `made_with`: the pp_hj version and the git commit it was built from.
* `base`: the grid the records extend: its name, whether it is the official package, its
  identity (section 15.1), for the official package the archive's SHA-256, `ancestors` (the
  identities of the grids the base was made from in turn) and `manifests` (the SHA-256 of the
  base's manifests that the pack left out because their banks changed). An overlay installs
  only on a grid with its base's identity, or on an enhanced grid made from it (whose base or
  ancestors include it). A pack needs a base: an overlay of a grid without `SHA256SUMS` could
  not be installed anywhere and is refused.
* `banks`: every bank of the archive with its family (`planar`, `nonplanar`, `qcd-1l`,
  `qcd-2l`), mass (QCD), records, the records of the base's bank and those added, size and
  SHA-256 (an overlay's banks have `base_records = 0`).
* `grown`: the records added in all, and the provenance of the grown records that entered the
  archive: their provenance texts up to the first `": "`, with counts. Every record keeps its full provenance text
  in its bank (for a grown QCD record: pp_hj's version and commit, the transport, the
  source record and file, the source point and path as exact rationals, the Taylor charts,
  the working precision and the transport's own error).

Readers refuse another `schema`. Fields may be added in later versions of the same schema.

### 15.4 The grown layer

`<grid>/grown/` (or a directory given as `grown_dir`) holds

* `grown_planar.pphj`, `grown_nonplanar.pphj`: version-1 banks, appended to under each
  file's lock (`PointBank::append`, sections 3 and 8);
* `qcd/<system>-<mass>.pphj` (`qcd-2l-top.pphj`, `qcd-2l-bottom.pphj`): version-2 banks of
  grown QCD records. Version-2 files are written once, so records are merged in by
  rewriting: under the layer's exclusive lock (`grown/.lock`, `flock`) the file is read, the
  new records added (at a point and root sheets that the file holds, the record with more
  verified digits, then the smaller largest error, is kept), the result written to a
  temporary file, synced and renamed over the old one, records ordered by point
  (`pp_hj::grids::grown::merge_qcd`). A killed writer leaves the old file and at most a
  temporary file; readers that opened the old file keep reading it.

Every writer of the layer takes its lock exclusively: the QCD merges of growth, the
electroweak appends of growth (around each file's own lock) and overlay installations, which
write every merged file next to its target and then rename them all, putting the old files
back on an error, so that an overlay is installed whole or not at all. `pack` holds the lock
shared for the whole pack, so its snapshot is consistent while runs grow the grid. Every
grown record read is decoded and its accuracy claim checked (once per process and record). Readers ignore grown QCD records at another mass ratio
than their file's and records below the grid's standard of accuracy (the fewest verified
digits that a record of the official bank claims: one loop 19 top, 20 bottom; two loops 17
top, 11 bottom; `pp_hj::grids::qcd_standard`); `pack` leaves them out. A grown QCD record
stores its values on the binary grid `2^(E - 24)` of each coefficient's error `E` rounded up
to a power of two, with the error `2^E (1 + 2^-24)`, as the converted grid does (section
14.4).
