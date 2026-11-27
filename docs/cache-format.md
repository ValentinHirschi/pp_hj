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
are stored, merged and searched, and describes the two banks derived from the grid of
the old Mathematica implementation. The Rust API is `pp_hj::cache`; the command-line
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

The frames are a self-describing log. If the footer is missing because a writer was
interrupted, `pp_hj_cache recover` rebuilds a bank from all complete frames.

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
are finite, errors are non-negative and the accuracy claim holds for every coefficient.

**Saving.** `PointBank::save` writes a new file: records ordered by `(s, t, b)` and
root sheets, provenance texts in order of first use, written to a temporary file,
synced and renamed. Two banks with the same records produce byte-identical files.

**Appending.** `PointBank::append` adds to an existing file the records it lacks or
holds less accurately: the footer is removed, frames are written in its place, and a
new footer follows. Existing frames are not touched, so open readers stay valid. The
file is locked exclusively during the operation. A superseded record remains in the
file until the bank is rewritten with `save`. An interrupted append leaves a file
without footer, which `load` refuses and `recover` reads.

**Chambers.** A boundary value can be transported along a straight path only inside a
region of constant sign of the invariants. The chamber of a point is the sign pattern
of `(s, t, u = b - s - t, b, 4 - b)`. For the non-planar family the sign of `4 - b + s`
is part of the chamber as well: it is the radicand of root 6, it vanishes inside the
physical region for the crossings whose first coordinate is negative, and a straight
path cannot cross it. A physical point with `0 < b < 4` therefore has its crossings in
three planar chambers and in up to five non-planar ones.

**Nearest search.** `nearest(family, target, limit)` returns the records of the
target's chamber closest to the target in the Euclidean distance of `(s, t, b)`.
Candidates come from a double-precision k-d tree per chamber; the search radius is
widened by the rounding error of double-precision distances and the candidates are
ranked with exact rational arithmetic, so the result is that of an exhaustive exact
search. Ties go to the record with more verified digits, then to the smaller
coordinates. A query can also require a minimum number of verified digits, given root
sheets, or the same `b` as the target. New records are searched linearly until they
exceed a quarter of their chamber's tree, which is then rebuilt.

**Concurrency.** A bank is shared between threads. Queries take a shared lock per
family and decode records outside it; inserts encode outside the lock.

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

`pp_hj_cache convert-legacy` reads a grid directory of the old implementation with a
pure-Rust parser (`pp_hj::cache::legacy`) and writes a bank. The grid is only read.

```sh
pp_hj_cache convert-legacy --family planar \
    --grid <grids>/Planar_EW1 --inventory legacy_hash_Planar_EW1.m \
    --output legacy_planar.pphj
pp_hj_cache convert-legacy --family nonplanar \
    --grid <grids>/NP_EW1 --inventory legacy_hash_NP_EW1.m \
    --output legacy_nonplanar.pphj
```

Rules of the conversion:

- values and errors as in section 4; a coefficient written as the exact number `0` has
  error zero;
- verified digits: the largest `d` with `error <= 10^-d`, capped at 24 (every record of
  the grid reaches the cap);
- root sheets: a root whose radicand is `threshold - variable`, for a variable among
  `s`, `t`, `b`, `u` and a threshold of the old solver (`{0, 1}` for `s` and `t`,
  `{0, 1, 4}` for `b` and `u`), is on the opposite sheet when the variable exceeds the
  threshold; all other roots are principal. The radicands are read from
  `data/gg_hg/integral-systems.json`. For both families this reproduces the sheets
  recorded with RustFlow's reference points and native seeds;
- provenance names the grid, the list the point appears in and the conversion rule.

Irregularities of the grid and how they are handled:

| irregularity | handling |
|---|---|
| File names carry a Mathematica hash that cannot be recomputed | every file is keyed on the point stored inside it; with an inventory `{s,t,b} -> "hash"` the stored point must equal the listed one |
| Four lines of the `Exists` lists hold two points (non-planar W: 2, planar Z: 1, non-planar Z: 1) | points are parsed by their braces, not by lines; all 16,300 W and 16,296 Z points per family are read |
| 92 planar and 90 non-planar files (W mass ratio) are in no `Exists` list | converted; their provenance says so |
| The file of the origin `(0,0,0)` holds a symbolic boundary condition (logarithms, zeta values, multiple polylogarithms; `delta = 0`) | skipped and reported; it is the only file not converted |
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
| size of the bank | 169,015,735 B | 226,319,756 B |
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
repository; they are meant to be hosted separately and placed next to the shipped
bank, or to be produced locally with the two commands above.

## 6. The shipped bank

`data/cache/planar.pphj` and `data/cache/nonplanar.pphj` (14.9 MB together) are a
thinned subset of the converted grid plus the 16 native seeds of `data/seeds`.
`data/cache/MANIFEST.json` records sizes, checksums and the statistics below. They were
produced by

```sh
pp_hj_cache import-json data/seeds/boundaries.json.gz --output-dir seeds
pp_hj_cache thin --input legacy_planar.pphj legacy_nonplanar.pphj \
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

**Loading.** `PointBank::load_dir(pp_hj::cache::default_bank_dir())` loads the shipped
bank: the directory is `data/cache` of the source tree, or the directory named by the
environment variable `PP_HJ_CACHE_DIR`. Every `*.pphj` file of the directory is merged,
so the converted grid of section 5 only needs to be placed there.

**Default masses.** The shipped records sit at `mH^2/mW^2 = 13074/5399` and
`mH^2/mZ^2 = 14631/7775`, the ratios of the old grid (`pp_hj::cache::legacy::legacy_b_w`
and `legacy_b_z`). Parameters with exactly these ratios find starting points with the
same `b`; any other ratio in `0 < b < 4` is in the same chambers and finds the same
records at a distance in `b`.

## 7. JSON seed bundle

`pp_hj_cache import-json` and `export-json` convert between banks and the bundle format
of `data/seeds` (schema `higgs-jet-supplied-boundaries-v1`: every number as
`[numerator, denominator, bits]`). The bundle fields without counterpart in a record
(label, mass, permutation, origin identity, the two digit counts) are carried in a
suffix ` [seed-bundle key=value; ...]` of the provenance text. Importing the shipped
bundle and exporting it again reproduces every record of the bundle, and importing the
export reproduces the bank files byte for byte.

## 8. Command-line tool

| command | purpose |
|---|---|
| `convert-legacy` | convert a grid of the old implementation |
| `info` | family, sizes, counts per boson and chamber, accuracy, provenance |
| `merge` | combine files into new ones |
| `append` | add records to an existing file without rewriting it |
| `thin` | select complete crossing groups under a size, count or radius limit |
| `coverage` | distance statistics of a thinned bank relative to a full one |
| `export-json`, `import-json` | conversion to and from the JSON seed bundle |
| `verify` | full integrity check (`--shallow`: checksums and index only) |
| `recover` | salvage a file without footer |
| `nearest` | list the records nearest to a point |
| `bench` | time loading and queries |

## 9. Tests

```sh
cargo test --release -p pp_hj -j 16 --lib cache
cargo test --release -p pp_hj -j 16 --test cache_bank --test cache_legacy
```

cover the encodings, bit-exact round trips, determinism, appending, rejection of
damaged and wrong-family files, recovery, the equality of the nearest search with an
exhaustive exact search (1,000 targets per family), concurrent inserts and queries,
thinning, the JSON bundle, a small grid directory in the syntax of the old
implementation, and the shipped bank. Five further tests need inputs that are not in
the repository and are ignored by default: the parser against the 16 records of
RustFlow's `fixtures/gg-hg/full-systems.json` (all 100 stored digits), the set of
converted points against the inventory of the old grid, the converted records against
the native seeds, the nearest search on the full banks, and the coverage of the full
grid by the shipped bank.

```sh
PPHJ_LEGACY_GRIDS=<dir with Planar_EW1 and NP_EW1> \
PPHJ_LEGACY_INVENTORY=<dir with legacy_hash_Planar_EW1.m and legacy_hash_NP_EW1.m> \
PPHJ_RUSTFLOW_FIXTURE=<RustFlow>/fixtures/gg-hg/full-systems.json \
PPHJ_LEGACY_BANKS=<dir with legacy_planar.pphj and legacy_nonplanar.pphj> \
cargo test --release -p pp_hj -j 16 --test cache_bank --test cache_legacy -- --include-ignored
```

## 10. Versioning

The schema version covers the layout and the encodings of this document. A reader
accepts exactly the versions it knows; version 1 readers reject everything else. The
flags byte and the reserved bytes of the header are zero in version 1.
