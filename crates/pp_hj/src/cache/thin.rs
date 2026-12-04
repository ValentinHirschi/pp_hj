//! Thinning: choose a well-spread subset of a bank that fits a size budget.
//!
//! # Crossing groups
//!
//! The form factors at a physical point `(s, t, u)` (with `s > 0`, `t, u < 0`,
//! `s + t + u = b`) need the masters of each family at four crossings of the invariants,
//! `(s, u, b)`, `(s, t, b)`, `(u, t, b)` and `(t, s, b)`. A stored physical point is only
//! usable when all four are present, so the unit of selection is the [`CrossingGroup`]:
//! the four records of every family in the bank. Groups are kept or dropped as a whole,
//! and a group that lacks a crossing in some family is never selected.
//!
//! # Selection rule
//!
//! Groups are selected by farthest-point sampling in the variables
//! `(ln(-t), ln(-u))`. The series expansions that transport a boundary value have radii
//! of convergence set by the distance to the singular surfaces `t = 0`, `u = 0` and
//! `s = b` (where `s - b = -t - u`), so the number of expansion steps between two points
//! grows with the logarithm of the ratio of their `|t|` and `|u|`, not with their
//! Euclidean distance: the grid of the old implementation spans nine orders of magnitude
//! in `|t|`. Farthest-point sampling adds, at each step, the group farthest from all
//! groups selected so far. After `k` steps the largest distance from any group to its
//! nearest selected group (the covering radius) is at most twice the smallest value any
//! choice of `k` groups can achieve, and the selection is nested: the first `k` groups of
//! a longer selection are the selection of size `k`.
//!
//! Distances are only defined inside a *cell*: groups with the same `b` and the same
//! signs of `4 - b + u` and `4 - b + t`. These are the signs that split the chambers of
//! the non-planar family for the crossings `(u, t, b)` and `(t, s, b)`; a record on the
//! other side cannot serve as a starting point. Every populated cell receives a group
//! before any cell receives a second one, so every chamber that the bank populates with
//! complete groups stays populated.
//!
//! Records outside the three physical chambers (the Euclidean base points of the old
//! grid) are not part of any group and are kept unchanged.

use std::collections::{BTreeMap, HashMap, HashSet};

use rayon::prelude::*;
use symbolica::domains::rational::Rational;

use super::{Chamber, FAMILIES, PointBank, Query, RecordInfo, sign};
use crate::ew::{BoundarySource, Family};
use crate::{Error, Result};

/// The four crossings of one physical phase-space point.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct CrossingGroup {
    /// `b = mH^2 / mV^2`.
    pub b: Rational,
    /// Physical `s > 0` in units of `mV^2`.
    pub s: Rational,
    /// Physical `t < 0`.
    pub t: Rational,
    /// Physical `u = b - s - t < 0`.
    pub u: Rational,
}

impl CrossingGroup {
    /// The group whose crossing `(u, t, b)` is `point`, if `point` lies in the chamber
    /// `s < 0, t < 0, u > 0` with `0 < b < 4`.
    pub fn from_third_crossing(point: &[Rational; 3]) -> Option<CrossingGroup> {
        let [first, second, b] = point;
        let third = &(b - first) - second;
        let four_minus_b = &Rational::from(4) - b;
        (sign(first) < 0
            && sign(second) < 0
            && sign(&third) > 0
            && sign(b) > 0
            && sign(&four_minus_b) > 0)
            .then(|| CrossingGroup {
                b: b.clone(),
                s: third,
                t: second.clone(),
                u: first.clone(),
            })
    }

    /// The four points `(s, u, b)`, `(s, t, b)`, `(u, t, b)`, `(t, s, b)`.
    pub fn crossings(&self) -> [[Rational; 3]; 4] {
        let point = |x: &Rational, y: &Rational| [x.clone(), y.clone(), self.b.clone()];
        [
            point(&self.s, &self.u),
            point(&self.s, &self.t),
            point(&self.u, &self.t),
            point(&self.t, &self.s),
        ]
    }

    /// The sampling coordinates `(ln(-t), ln(-u))`.
    pub fn coordinates(&self) -> [f64; 2] {
        [(-self.t.to_f64()).ln(), (-self.u.to_f64()).ln()]
    }

    /// The cell of the group: `b` and the signs of `4 - b + u` and `4 - b + t`.
    pub fn cell(&self) -> (Rational, i8, i8) {
        let four_minus_b = &Rational::from(4) - &self.b;
        (
            self.b.clone(),
            sign(&(&four_minus_b + &self.u)),
            sign(&(&four_minus_b + &self.t)),
        )
    }
}

fn log_distance(a: &[f64; 2], b: &[f64; 2]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt()
}

/// The records of a bank arranged by crossing groups.
pub struct Grouping {
    /// Groups whose four crossings are present in every non-empty family, sorted.
    pub complete: Vec<CrossingGroup>,
    /// Groups with at least one crossing missing in some non-empty family, sorted.
    pub incomplete: Vec<CrossingGroup>,
    /// Stored size in bytes of the records of each complete group (all families).
    pub bytes: Vec<u64>,
    /// Number of records of each family in non-physical chambers.
    pub unphysical_records: [usize; 2],
    /// Number of records of each family in physical chambers that belong to no complete
    /// group.
    pub orphan_records: [usize; 2],
}

/// Arrange the records of `bank` by crossing groups.
pub fn grouping(bank: &PointBank) -> Grouping {
    let infos: [Vec<RecordInfo>; 2] = [bank.infos(Family::Planar), bank.infos(Family::Nonplanar)];
    let present: Vec<usize> = (0..2).filter(|&f| !infos[f].is_empty()).collect();
    // Stored bytes per point (all root-sheet variants together).
    let mut bytes_at: [HashMap<&[Rational; 3], u64>; 2] = [HashMap::new(), HashMap::new()];
    for &family in &present {
        for info in &infos[family] {
            *bytes_at[family].entry(&info.point).or_insert(0) +=
                PointBank::record_size_estimate(info);
        }
    }
    let mut candidates: HashSet<CrossingGroup> = HashSet::new();
    for &family in &present {
        for info in &infos[family] {
            if let Some(group) = CrossingGroup::from_third_crossing(&info.point) {
                candidates.insert(group);
            }
        }
    }
    let mut complete = Vec::new();
    let mut incomplete = Vec::new();
    for group in candidates {
        let crossings = group.crossings();
        let all_present = present.iter().all(|&family| {
            crossings
                .iter()
                .all(|point| bytes_at[family].contains_key(point))
        });
        if all_present {
            complete.push(group);
        } else {
            incomplete.push(group);
        }
    }
    complete.sort();
    incomplete.sort();
    let bytes = complete
        .iter()
        .map(|group| {
            let crossings = group.crossings();
            present
                .iter()
                .map(|&family| {
                    crossings
                        .iter()
                        .map(|point| bytes_at[family][point])
                        .sum::<u64>()
                })
                .sum()
        })
        .collect();
    let mut members: [HashSet<[Rational; 3]>; 2] = [HashSet::new(), HashSet::new()];
    for group in &complete {
        for point in group.crossings() {
            for &family in &present {
                members[family].insert(point.clone());
            }
        }
    }
    let mut unphysical_records = [0usize; 2];
    let mut orphan_records = [0usize; 2];
    for &family in &present {
        for info in &infos[family] {
            if !info.chamber.is_physical() {
                unphysical_records[family] += 1;
            } else if !members[family].contains(&info.point) {
                orphan_records[family] += 1;
            }
        }
    }
    Grouping {
        complete,
        incomplete,
        bytes,
        unphysical_records,
        orphan_records,
    }
}

/// Limits of a thinning. The selection stops as soon as one of the limits that are set
/// is reached; with none set, every complete group is selected.
#[derive(Clone, Debug, Default)]
pub struct ThinOptions {
    /// Largest number of crossing groups to keep.
    pub max_groups: Option<usize>,
    /// Largest total size in bytes of the kept records as stored in bank files (all
    /// families together, including the records kept outside the groups).
    pub max_bytes: Option<u64>,
    /// Stop when every group is within this distance, in `(ln(-t), ln(-u))`, of a
    /// selected group of its cell.
    pub radius: Option<f64>,
    /// Points whose groups are selected first, whatever the limits (for example the
    /// points of more accurate records that will be merged into the thinned bank).
    pub forced_points: Vec<[Rational; 3]>,
    /// Accept a selection that leaves a populated cell without a group. By default,
    /// [`plan`] fails when the limits are too tight to seed every cell, since the
    /// thinned bank would then lack starting points in a chamber the input covers.
    pub allow_uncovered: bool,
}

/// The result of planning a thinning.
#[derive(Clone, Debug)]
pub struct ThinPlan {
    /// The selected groups, in the order of selection.
    pub selected: Vec<CrossingGroup>,
    /// `covering_radius[k]` is the largest distance from any complete group to the nearest
    /// of the first `k + 1` selected groups of its cell (infinite while some cell has no
    /// selected group).
    pub covering_radius: Vec<f64>,
    /// Number of complete groups of the bank.
    pub complete_groups: usize,
    /// Number of incomplete groups of the bank (never selected).
    pub incomplete_groups: usize,
    /// Number of cells populated by complete groups.
    pub cells: usize,
    /// How many of the selected groups were forced.
    pub forced_groups: usize,
    /// Estimated size in bytes of the selected records in bank files.
    pub estimated_bytes: u64,
}

/// Choose crossing groups of `bank` by farthest-point sampling (see the
/// [module documentation](self)).
///
/// Fails with [`Error::InvalidInput`] when the limits leave a cell that holds complete
/// groups without a selected one, unless [`ThinOptions::allow_uncovered`] is set.
pub fn plan(bank: &PointBank, options: &ThinOptions) -> Result<ThinPlan> {
    if options.radius.is_some_and(|r| !(r >= 0.0)) {
        return Err(Error::InvalidInput(
            "the thinning radius must be a non-negative number".into(),
        ));
    }
    let grouping = grouping(bank);
    let groups = &grouping.complete;
    let coordinates: Vec<[f64; 2]> = groups.iter().map(CrossingGroup::coordinates).collect();
    let mut cell_ids: BTreeMap<(Rational, i8, i8), usize> = BTreeMap::new();
    for group in groups {
        let next = cell_ids.len();
        cell_ids.entry(group.cell()).or_insert(next);
    }
    // Number cells in key order so that the selection does not depend on hash order.
    for (index, id) in cell_ids.values_mut().enumerate() {
        *id = index;
    }
    let cell_of: Vec<usize> = groups.iter().map(|group| cell_ids[&group.cell()]).collect();
    let mut cell_members: Vec<Vec<usize>> = vec![Vec::new(); cell_ids.len()];
    for (index, &cell) in cell_of.iter().enumerate() {
        cell_members[cell].push(index);
    }

    // Size of what is kept regardless of the selection: file overheads and the records
    // outside the physical chambers.
    let mut estimated_bytes = 0u64;
    for family in FAMILIES {
        let infos = bank.infos(family);
        if infos.is_empty() {
            continue;
        }
        // Count every provenance text of the bank once: an upper bound for any subset.
        let mut kept: Vec<RecordInfo> = Vec::new();
        let mut texts: HashSet<&str> = HashSet::new();
        for info in &infos {
            if !info.chamber.is_physical() {
                kept.push(info.clone());
            } else if texts.insert(&*info.provenance) {
                let mut marker = info.clone();
                marker.stored_bytes = 0;
                kept.push(marker);
            }
        }
        estimated_bytes += PointBank::file_size_estimate(&kept);
    }

    let mut distance = vec![f64::INFINITY; groups.len()];
    let mut chosen = vec![false; groups.len()];
    let mut selected = Vec::new();
    let mut covering_radius = Vec::new();
    let mut select = |index: usize,
                      distance: &mut Vec<f64>,
                      chosen: &mut Vec<bool>,
                      estimated_bytes: &mut u64| {
        chosen[index] = true;
        distance[index] = 0.0;
        for &other in &cell_members[cell_of[index]] {
            let d = log_distance(&coordinates[index], &coordinates[other]);
            if d < distance[other] {
                distance[other] = d;
            }
        }
        *estimated_bytes += grouping.bytes[index];
        selected.push(groups[index].clone());
        covering_radius.push(distance.iter().copied().fold(0.0, f64::max));
    };

    let forced: HashSet<&[Rational; 3]> = options.forced_points.iter().collect();
    let mut forced_groups = 0;
    if !forced.is_empty() {
        for (index, group) in groups.iter().enumerate() {
            if group.crossings().iter().any(|point| forced.contains(point)) {
                select(index, &mut distance, &mut chosen, &mut estimated_bytes);
                forced_groups += 1;
            }
        }
    }

    loop {
        if options
            .max_groups
            .is_some_and(|limit| chosen.iter().filter(|&&c| c).count() >= limit)
        {
            break;
        }
        // The farthest group; an uncovered cell (infinite distance) comes first and is
        // seeded with the group nearest to the coordinate-wise median of the cell.
        let Some((mut next, &farthest)) = distance
            .iter()
            .enumerate()
            .filter(|(index, _)| !chosen[*index])
            .max_by(|a, b| a.1.total_cmp(b.1).then(b.0.cmp(&a.0)))
        else {
            break;
        };
        if farthest.is_infinite() {
            let members = &cell_members[cell_of[next]];
            let median = |axis: usize| {
                let mut values: Vec<f64> = members.iter().map(|&i| coordinates[i][axis]).collect();
                values.sort_by(f64::total_cmp);
                values[values.len() / 2]
            };
            let centre = [median(0), median(1)];
            next = *members
                .iter()
                .min_by(|&&a, &&b| {
                    log_distance(&coordinates[a], &centre)
                        .total_cmp(&log_distance(&coordinates[b], &centre))
                        .then(a.cmp(&b))
                })
                .expect("a cell has at least one group");
        } else if options.radius.is_some_and(|radius| farthest <= radius) {
            break;
        }
        if options
            .max_bytes
            .is_some_and(|limit| estimated_bytes + grouping.bytes[next] > limit)
        {
            break;
        }
        select(next, &mut distance, &mut chosen, &mut estimated_bytes);
    }

    let mut seeded = vec![false; cell_ids.len()];
    for (index, &selected) in chosen.iter().enumerate() {
        if selected {
            seeded[cell_of[index]] = true;
        }
    }
    let unseeded = seeded.iter().filter(|&&seeded| !seeded).count();
    if unseeded > 0 && !options.allow_uncovered {
        return Err(Error::InvalidInput(format!(
            "the limits leave {unseeded} of {} populated cells without a crossing group ({} groups selected); raise the limits or allow uncovered cells",
            cell_ids.len(),
            selected.len()
        )));
    }

    Ok(ThinPlan {
        selected,
        covering_radius,
        complete_groups: groups.len(),
        incomplete_groups: grouping.incomplete.len(),
        cells: cell_ids.len(),
        forced_groups,
        estimated_bytes,
    })
}

/// The subset of `bank` described by `plan`: the records at the crossings of the selected
/// groups and all records outside the three physical chambers.
pub fn apply(bank: &PointBank, plan: &ThinPlan) -> Result<PointBank> {
    let mut keep: HashSet<[Rational; 3]> = HashSet::new();
    for group in &plan.selected {
        keep.extend(group.crossings());
    }
    bank.filtered(|info| !info.chamber.is_physical() || keep.contains(&info.point))
}

/// Order statistics of a sample.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Quantiles {
    /// Sample size.
    pub count: usize,
    /// Smallest value.
    pub min: f64,
    /// Median.
    pub median: f64,
    /// 90th percentile.
    pub p90: f64,
    /// 99th percentile.
    pub p99: f64,
    /// Largest value.
    pub max: f64,
    /// Arithmetic mean.
    pub mean: f64,
}

impl Quantiles {
    /// Statistics of `values` (all zero for an empty sample).
    pub fn of(mut values: Vec<f64>) -> Quantiles {
        if values.is_empty() {
            return Quantiles::default();
        }
        values.sort_by(f64::total_cmp);
        let at = |fraction: f64| {
            let index = (fraction * (values.len() - 1) as f64).round() as usize;
            values[index.min(values.len() - 1)]
        };
        Quantiles {
            count: values.len(),
            min: values[0],
            median: at(0.5),
            p90: at(0.9),
            p99: at(0.99),
            max: values[values.len() - 1],
            mean: values.iter().sum::<f64>() / values.len() as f64,
        }
    }
}

/// Coverage of one chamber of one boson by a thinned bank.
#[derive(Clone, Debug)]
pub struct ChamberCoverage {
    /// The family.
    pub family: Family,
    /// `b = mH^2 / mV^2` of the records.
    pub b: Rational,
    /// The chamber.
    pub chamber: Chamber,
    /// Records of the full bank in this chamber.
    pub records: usize,
    /// Records of the thinned bank in this chamber.
    pub retained: usize,
    /// Euclidean distance in `(s, t, b)` from each record of the full bank to the
    /// nearest record of the thinned bank with the same `b` in the same chamber. Empty
    /// when the thinned bank has no such record.
    pub distance: Quantiles,
    /// The same distance divided by the Euclidean norm of `(s, t)` of the record.
    pub relative_distance: Quantiles,
}

/// How well a thinned bank covers the bank it was taken from.
#[derive(Clone, Debug)]
pub struct CoverageReport {
    /// Complete crossing groups of the full bank.
    pub groups: usize,
    /// Complete crossing groups of the thinned bank.
    pub retained_groups: usize,
    /// Distance in `(ln(-t), ln(-u))` from each complete group of the full bank to the
    /// nearest group of the thinned bank in the same cell.
    pub log_distance: Quantiles,
    /// The largest factor by which `|t|` or `|u|` of a full-bank group differs from that
    /// of its nearest retained group, `exp` of the largest log distance.
    pub worst_factor: f64,
    /// Groups of the full bank whose cell holds no group of the thinned bank.
    pub uncovered_groups: usize,
    /// Per family, boson and chamber statistics, sorted.
    pub chambers: Vec<ChamberCoverage>,
}

/// [`coverage`] on a private pool of `threads` worker threads (at least one; on a platform
/// without threads on the calling thread).
pub fn coverage_with_threads(
    full: &PointBank,
    thinned: &PointBank,
    threads: usize,
) -> Result<CoverageReport> {
    super::on_workers(threads, || coverage(full, thinned))
}

/// Measure how well `thinned` covers `full`: the distribution of the distance from every
/// record (and every crossing group) of `full` to the nearest one retained in `thinned`.
///
/// **Threads:** the per-record searches run on the *current* rayon pool, which outside
/// [`rayon::ThreadPool::install`] is the global pool with one thread per logical CPU. Use
/// [`coverage_with_threads`] to bound the number of threads. On a platform without threads
/// ([`crate::platform::THREADS`]) they run on the calling thread.
pub fn coverage(full: &PointBank, thinned: &PointBank) -> CoverageReport {
    let full_groups = grouping(full).complete;
    let retained = grouping(thinned).complete;
    let mut by_cell: HashMap<(Rational, i8, i8), Vec<[f64; 2]>> = HashMap::new();
    for group in &retained {
        by_cell
            .entry(group.cell())
            .or_default()
            .push(group.coordinates());
    }
    let mut uncovered_groups = 0;
    let mut log_distances = Vec::with_capacity(full_groups.len());
    for group in &full_groups {
        match by_cell.get(&group.cell()) {
            None => uncovered_groups += 1,
            Some(retained) => {
                let here = group.coordinates();
                log_distances.push(
                    retained
                        .iter()
                        .map(|other| log_distance(&here, other))
                        .fold(f64::INFINITY, f64::min),
                );
            }
        }
    }
    let log_distance = Quantiles::of(log_distances);

    // Distances are measured to records of the same boson: a starting point with another
    // `b` is usable only by a transport that also moves in `b`.
    let mut chambers = Vec::new();
    for family in FAMILIES {
        let infos = full.infos(family);
        if infos.is_empty() {
            continue;
        }
        let mut by_b: BTreeMap<Rational, Vec<&RecordInfo>> = BTreeMap::new();
        for info in &infos {
            by_b.entry(info.point[2].clone()).or_default().push(info);
        }
        let mut retained_counts: HashMap<(Rational, Chamber), usize> = HashMap::new();
        for info in thinned.infos(family) {
            *retained_counts
                .entry((info.point[2].clone(), info.chamber))
                .or_insert(0) += 1;
        }
        let same_boson = Query {
            limit: 1,
            same_b: true,
            ..Query::default()
        };
        for (b, members) in by_b {
            let search = |info: &&RecordInfo| {
                thinned
                    .nearest_info(family, &info.point, &same_boson)
                    .first()
                    .map(|(distance2, _)| {
                        let distance = distance2.to_f64().sqrt();
                        let norm = (info.point[0].to_f64().powi(2)
                            + info.point[1].to_f64().powi(2))
                        .sqrt();
                        (distance, distance / norm)
                    })
            };
            // on the current rayon pool; on a platform without threads on the calling thread
            let nearest: Vec<Option<(f64, f64)>> = if crate::platform::THREADS {
                members.par_iter().map(search).collect()
            } else {
                members.iter().map(search).collect()
            };
            let mut samples: BTreeMap<Chamber, (usize, Vec<f64>, Vec<f64>)> = BTreeMap::new();
            for (info, found) in members.iter().zip(nearest) {
                let entry = samples
                    .entry(info.chamber)
                    .or_insert_with(|| (0, Vec::new(), Vec::new()));
                entry.0 += 1;
                if let Some((distance, relative)) = found {
                    entry.1.push(distance);
                    entry.2.push(relative);
                }
            }
            for (chamber, (records, distances, relatives)) in samples {
                chambers.push(ChamberCoverage {
                    family,
                    b: b.clone(),
                    chamber,
                    records,
                    retained: retained_counts
                        .get(&(b.clone(), chamber))
                        .copied()
                        .unwrap_or(0),
                    distance: Quantiles::of(distances),
                    relative_distance: Quantiles::of(relatives),
                });
            }
        }
    }
    CoverageReport {
        groups: full_groups.len(),
        retained_groups: retained.len(),
        worst_factor: log_distance.max.exp(),
        log_distance,
        uncovered_groups,
        chambers,
    }
}

/// Number of records of `bank` per family, for reports.
pub fn record_counts(bank: &PointBank) -> [usize; 2] {
    [bank.len(Family::Planar), bank.len(Family::Nonplanar)]
}
