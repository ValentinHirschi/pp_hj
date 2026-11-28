//! A static three-dimensional k-d tree over `f64` points with k-nearest and radius
//! queries. Distances are squared Euclidean distances computed in double precision; the
//! caller is responsible for the exact final ranking.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// A candidate of a nearest-neighbour search: squared distance and caller-defined id.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Candidate {
    pub distance2: f64,
    pub id: u32,
}

impl Eq for Candidate {}

impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.distance2
            .total_cmp(&other.distance2)
            .then(self.id.cmp(&other.id))
    }
}

impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// The `capacity` best candidates seen so far.
pub(crate) struct Best {
    capacity: usize,
    heap: BinaryHeap<Candidate>,
}

impl Best {
    /// Keep the `capacity` best candidates. Memory grows with the candidates offered, so
    /// a capacity far beyond them costs nothing.
    pub(crate) fn new(capacity: usize) -> Self {
        Best {
            capacity,
            heap: BinaryHeap::with_capacity(capacity.min(1024) + 1),
        }
    }

    /// The squared distance a new candidate must not exceed to be kept.
    pub(crate) fn bound(&self) -> f64 {
        if self.heap.len() < self.capacity {
            f64::INFINITY
        } else {
            self.heap.peek().map_or(f64::INFINITY, |c| c.distance2)
        }
    }

    pub(crate) fn offer(&mut self, distance2: f64, id: u32) {
        if self.capacity == 0 {
            return;
        }
        if self.heap.len() < self.capacity {
            self.heap.push(Candidate { distance2, id });
        } else if distance2 < self.bound() {
            self.heap.pop();
            self.heap.push(Candidate { distance2, id });
        }
    }

    pub(crate) fn is_full(&self) -> bool {
        self.heap.len() >= self.capacity
    }

    pub(crate) fn into_vec(self) -> Vec<Candidate> {
        self.heap.into_vec()
    }
}

/// Squared Euclidean distance in double precision.
#[inline]
pub(crate) fn distance2(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let d0 = a[0] - b[0];
    let d1 = a[1] - b[1];
    let d2 = a[2] - b[2];
    d0 * d0 + d1 * d1 + d2 * d2
}

/// A balanced k-d tree stored as arrays in tree order: the node of the range `[lo, hi)`
/// is its middle element, the two halves are its subtrees.
#[derive(Default)]
pub(crate) struct KdTree {
    points: Vec<[f64; 3]>,
    ids: Vec<u32>,
    axes: Vec<u8>,
}

impl KdTree {
    /// Build the tree of the given `(point, id)` pairs.
    pub(crate) fn build(mut items: Vec<([f64; 3], u32)>) -> Self {
        let mut axes = vec![0u8; items.len()];
        Self::split(&mut items, &mut axes);
        KdTree {
            points: items.iter().map(|item| item.0).collect(),
            ids: items.iter().map(|item| item.1).collect(),
            axes,
        }
    }

    fn split(items: &mut [([f64; 3], u32)], axes: &mut [u8]) {
        if items.len() <= 1 {
            return;
        }
        // Split along the axis of largest extent: the points of one boson share `b`.
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for (point, _) in items.iter() {
            for axis in 0..3 {
                low[axis] = low[axis].min(point[axis]);
                high[axis] = high[axis].max(point[axis]);
            }
        }
        let axis = (0..3)
            .max_by(|&a, &b| (high[a] - low[a]).total_cmp(&(high[b] - low[b])))
            .expect("three axes");
        let middle = items.len() / 2;
        items.select_nth_unstable_by(middle, |a, b| {
            a.0[axis].total_cmp(&b.0[axis]).then(a.1.cmp(&b.1))
        });
        axes[middle] = axis as u8;
        let (left, right) = items.split_at_mut(middle);
        let (axes_left, axes_right) = axes.split_at_mut(middle);
        Self::split(left, axes_left);
        Self::split(&mut right[1..], &mut axes_right[1..]);
    }

    /// Number of points.
    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.points.len()
    }

    /// Offer every accepted point that can still improve `best`.
    pub(crate) fn nearest(&self, target: &[f64; 3], accept: &dyn Fn(u32) -> bool, best: &mut Best) {
        self.nearest_in(0, self.points.len(), target, accept, best);
    }

    fn nearest_in(
        &self,
        lo: usize,
        hi: usize,
        target: &[f64; 3],
        accept: &dyn Fn(u32) -> bool,
        best: &mut Best,
    ) {
        if lo >= hi {
            return;
        }
        let middle = lo + (hi - lo) / 2;
        let point = &self.points[middle];
        let d2 = distance2(target, point);
        if d2 <= best.bound() && accept(self.ids[middle]) {
            best.offer(d2, self.ids[middle]);
        }
        let axis = self.axes[middle] as usize;
        let offset = target[axis] - point[axis];
        let (near, far) = if offset < 0.0 {
            ((lo, middle), (middle + 1, hi))
        } else {
            ((middle + 1, hi), (lo, middle))
        };
        self.nearest_in(near.0, near.1, target, accept, best);
        if offset * offset <= best.bound() {
            self.nearest_in(far.0, far.1, target, accept, best);
        }
    }

    /// Append every accepted point whose squared distance to `target` is at most
    /// `radius2`.
    pub(crate) fn within(
        &self,
        target: &[f64; 3],
        radius2: f64,
        accept: &dyn Fn(u32) -> bool,
        out: &mut Vec<Candidate>,
    ) {
        self.within_in(0, self.points.len(), target, radius2, accept, out);
    }

    fn within_in(
        &self,
        lo: usize,
        hi: usize,
        target: &[f64; 3],
        radius2: f64,
        accept: &dyn Fn(u32) -> bool,
        out: &mut Vec<Candidate>,
    ) {
        if lo >= hi {
            return;
        }
        let middle = lo + (hi - lo) / 2;
        let point = &self.points[middle];
        let d2 = distance2(target, point);
        if d2 <= radius2 && accept(self.ids[middle]) {
            out.push(Candidate {
                distance2: d2,
                id: self.ids[middle],
            });
        }
        let axis = self.axes[middle] as usize;
        let offset = target[axis] - point[axis];
        let (near, far) = if offset < 0.0 {
            ((lo, middle), (middle + 1, hi))
        } else {
            ((middle + 1, hi), (lo, middle))
        };
        self.within_in(near.0, near.1, target, radius2, accept, out);
        if offset * offset <= radius2 {
            self.within_in(far.0, far.1, target, radius2, accept, out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pseudo_random(state: &mut u64) -> f64 {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    #[test]
    fn matches_linear_search() {
        let mut state = 7u64;
        let mut items = Vec::new();
        for id in 0..2000u32 {
            // Clustered, with repeated coordinates along the third axis.
            let scale = if id % 3 == 0 { 1.0e-3 } else { 50.0 };
            items.push((
                [
                    scale * pseudo_random(&mut state),
                    -scale * pseudo_random(&mut state),
                    if id % 2 == 0 { 2.42 } else { 1.88 },
                ],
                id,
            ));
        }
        let tree = KdTree::build(items.clone());
        assert_eq!(tree.len(), items.len());
        let accept = |id: u32| id % 7 != 0;
        for _ in 0..200 {
            let target = [
                60.0 * pseudo_random(&mut state) - 5.0,
                -60.0 * pseudo_random(&mut state) + 5.0,
                2.0,
            ];
            let mut expected: Vec<Candidate> = items
                .iter()
                .filter(|item| accept(item.1))
                .map(|item| Candidate {
                    distance2: distance2(&target, &item.0),
                    id: item.1,
                })
                .collect();
            expected.sort();
            let mut best = Best::new(9);
            tree.nearest(&target, &accept, &mut best);
            assert!(best.is_full());
            let mut found = best.into_vec();
            found.sort();
            assert_eq!(found, expected[..9]);
            let radius2 = expected[40].distance2;
            let mut inside = Vec::new();
            tree.within(&target, radius2, &accept, &mut inside);
            inside.sort();
            let count = expected.iter().filter(|c| c.distance2 <= radius2).count();
            assert_eq!(inside, expected[..count]);
        }
    }
}
