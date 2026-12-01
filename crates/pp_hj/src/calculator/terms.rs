//! Named matrix-element terms: squares and interferences of the `g g -> H g`
//! contributions, parsed from the old plugin's coupling-order strings or from readable
//! names.
//!
//! # Three spellings
//!
//! | readable name       | identifier | old coupling orders            |
//! |---------------------|------------|--------------------------------|
//! | `\|HEFT\|^2`        | `heft2`    | `GGGHEFT^2==2`                 |
//! | `\|top\|^2`         | `top2`     | `GGGHQCD^2==2`                 |
//! | `\|EW\|^2`          | `ew2`      | `GGGHEW^2==2`                  |
//! | `2Re(EW HEFT*)`     | `ew_heft`  | `GGGHEW^2==1 GGGHEFT^2==1`     |
//! | `2Re(top HEFT*)`    | `top_heft` | `GGGHQCD^2==1 GGGHEFT^2==1`    |
//! | `2Re(EW top*)`      | `ew_top`   | `GGGHQCD^2==1 GGGHEW^2==1`     |
//! | `\|W\|^2`           | `w2`       | `WW^2==2`                      |
//! | `\|Z\|^2`           | `z2`       | `ZZ^2==2`                      |
//! | `2Re(W Z*)`         | `w_z`      | `ZZ^2==1 WW^2==1`              |
//! | `\|top+EW\|^2`      | `top_ew2`  | `GGGHEFT^2==0`                 |
//!
//! and every other combination of the four amplitudes `HEFT`, `top`, `W` and `Z`
//! (`EW = W + Z`):
//!
//! * **readable names**: `|A+B+...|^2` for the modulus squared of a coherent sum and
//!   `2Re(L R*)` for an interference, where `L` and `R` are names or parenthesised sums
//!   such as `2Re((HEFT+top) EW*)`; names are case-insensitive (`top`, `toploop` and
//!   `top-loop` are the same);
//! * **identifiers**: the lower-case names joined by `_` with a trailing `2` for a
//!   modulus squared (`heft_top2` is `|HEFT+top|^2`), or two names joined by `_` for an
//!   interference (`w_heft` is `2Re(W HEFT*)`);
//! * **coupling orders** of the old UFO model, as the old `generate` command took them
//!   (`GGGHEW^2==1 GGGHEFT^2==1`, also `GGGHEW=1 GGGHEFT=1` as the old `check` printed
//!   them, `QCD^2==6` is accepted and always satisfied). An order constraint `X^2==n`
//!   selects every product of two amplitudes whose orders `X` add up to `n`, exactly as
//!   MadGraph's squared-order constraints did; unconstrained orders are free. The
//!   amplitude orders are those of `UFO_model_gggH/couplings.py`: HEFT `GGGHEFT=1`,
//!   top loop `GGGHQCD=1`, W `GGGHEW=1 WW=1`, Z `GGGHEW=1 ZZ=1`, all with `QCD=3`, and
//!   `QED=1` (HEFT, top) or `QED=3` (W, Z).
//!
//! A selection that is not one [`Term`], for example `|HEFT|^2 + |top|^2` (names can be
//! added with ` + `), is evaluated as the sum of the fewest terms that cover it
//! ([`NamedTerm::terms`]); pieces that form one coherent square are merged
//! (`|W|^2 + |Z|^2 + 2Re(W Z*)` is `|EW|^2`).
//!
//! # QCD pieces
//!
//! The pure-QCD pieces of [`crate::qcd`] take part in readable names and identifiers:
//! `bottom` (`b`), the two-loop pieces `ytqcd`, `ytmt`, `ytmb`, `ybqcd`, `ybmb`, `ybmt`, and
//! the groups `qcd1l` (`top + bottom`), `qcd2l` (the six two-loop pieces), `qcd2lt`
//! (`ytqcd + ytmt + ytmb`) and `qcd2lb` (`ybqcd + ybmb + ybmt`), for example
//! `2Re((ytqcd+ytmt) top*)`, `2Re(qcd2l qcd1l*)`, `|qcd1l|^2` or `qcd1l2`. The plugin's
//! coupling orders select the corresponding terms: `GGHG1LQCD^2==2` (or `QQHG1LQCD`) is
//! `|qcd1l|^2`, `GGHG1LQCD^2==1 GGHG2LQCD^2==1` is `2Re(qcd2l qcd1l*)` and
//! `GGHG2LQCD^2==2` is `|qcd2l|^2`. Every constraint applies: each of the plugin's
//! amplitudes carries `PPHJ=1`, `QCD=5` and `QED=1`, so `PPHJ^2==2` (present in the
//! plugin's commands), `QCD^2==10` and `QED^2==2` are accepted and other values select
//! nothing (an error), as do contradicting repeats (`GGHG1LQCD` and `QQHG1LQCD` are one
//! order); an omitted one- or two-loop order is 0. A coherent sum names each amplitude
//! once (`|qcd1l+bottom|^2` is an error). Sums with QCD pieces are kept as the listed
//! terms (no merging), and their coupling orders are not reported ([`NamedTerm::orders`]
//! gives `None`).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::str::FromStr;

use crate::matrix_element::Term;
use crate::{Contribution, Error, Result};

/// The four amplitude-level contributions, in the order of [`Contribution`].
pub const CONTRIBUTIONS: [Contribution; 4] = [
    Contribution::Heft,
    Contribution::TopLoop,
    Contribution::EwW,
    Contribution::EwZ,
];

/// The coupling orders of the old UFO model (`UFO_model_gggH/coupling_orders.py`) with
/// their hierarchies, in the order of the model file. MadGraph listed squared split
/// orders sorted by hierarchy and then by this order.
pub const COUPLING_ORDERS: [(&str, u32); 9] = [
    ("QCD", 1),
    ("QED", 2),
    ("GGGHQCD", 1),
    ("GGGHEW", 1),
    ("GGHEW", 1),
    ("ZZ", 2),
    ("WW", 2),
    ("GGHEFT", 1),
    ("GGGHEFT", 2),
];

/// One squared-order constraint `order^2 == value` of the old `generate` command.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct OrderConstraint {
    /// The coupling order, one of [`COUPLING_ORDERS`] (canonical upper-case spelling).
    pub order: &'static str,
    /// The required sum of the order over the amplitude and the conjugate amplitude.
    pub value: u32,
}

impl fmt::Display for OrderConstraint {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}^2=={}", self.order, self.value)
    }
}

/// Position of an order in MadGraph's listing: hierarchy, then model order.
pub(crate) fn order_rank(order: &str) -> (u32, usize) {
    COUPLING_ORDERS
        .iter()
        .enumerate()
        .find(|(_, (name, _))| *name == order)
        .map_or((u32::MAX, usize::MAX), |(index, (_, hierarchy))| {
            (*hierarchy, index)
        })
}

/// The hierarchy of a coupling order (`u32::MAX` for an unknown name).
pub(crate) fn order_hierarchy(order: &str) -> u32 {
    order_rank(order).0
}

fn canonical_order(name: &str) -> Option<&'static str> {
    COUPLING_ORDERS
        .iter()
        .map(|(order, _)| *order)
        .find(|order| order.eq_ignore_ascii_case(name))
}

/// Parse squared-order constraints such as `GGGHEW^2==1 GGGHEFT^2==1 QCD^2==6` (also
/// `NAME==n` and `NAME=n`, separated by blanks or commas; names are case-insensitive).
///
/// # Errors
/// [`Error::InvalidInput`] for an unknown order, a malformed token, a value that is not a
/// non-negative integer, contradicting constraints or an empty text.
pub fn parse_order_constraints(text: &str) -> Result<Vec<OrderConstraint>> {
    let mut constraints: BTreeMap<&'static str, u32> = BTreeMap::new();
    for token in text
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter(|token| !token.is_empty())
    {
        let invalid = || {
            Error::InvalidInput(format!(
                "'{token}' is not a coupling-order constraint such as GGGHEW^2==1"
            ))
        };
        let (name, value) = if let Some((name, value)) = token.split_once("==") {
            (name, value)
        } else if let Some((name, value)) = token.split_once('=') {
            (name, value)
        } else {
            return Err(invalid());
        };
        let name = name
            .strip_suffix("^2")
            .or_else(|| name.strip_suffix("**2"))
            .unwrap_or(name);
        let order = canonical_order(name).ok_or_else(|| {
            Error::InvalidInput(format!(
                "unknown coupling order '{name}' in '{token}' (known: {})",
                COUPLING_ORDERS
                    .iter()
                    .map(|(order, _)| *order)
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
        })?;
        let value: u32 = value.trim().parse().map_err(|_| invalid())?;
        if let Some(previous) = constraints.insert(order, value)
            && previous != value
        {
            return Err(Error::InvalidInput(format!(
                "contradicting constraints {order}^2=={previous} and {order}^2=={value}"
            )));
        }
    }
    if constraints.is_empty() {
        return Err(Error::InvalidInput(
            "no coupling-order constraint given".into(),
        ));
    }
    let mut list: Vec<OrderConstraint> = constraints
        .into_iter()
        .map(|(order, value)| OrderConstraint { order, value })
        .collect();
    list.sort_by_key(|constraint| order_rank(constraint.order));
    Ok(list)
}

/// The order `order` of the amplitude of one contribution (`UFO_model_gggH/couplings.py`).
pub fn amplitude_order(contribution: Contribution, order: &str) -> u32 {
    match (contribution, order) {
        (_, "QCD") => 3,
        (Contribution::Heft | Contribution::TopLoop, "QED") => 1,
        (Contribution::EwW | Contribution::EwZ, "QED") => 3,
        (Contribution::Heft, "GGGHEFT") => 1,
        (Contribution::TopLoop, "GGGHQCD") => 1,
        (Contribution::EwW | Contribution::EwZ, "GGGHEW") => 1,
        (Contribution::EwW, "WW") => 1,
        (Contribution::EwZ, "ZZ") => 1,
        _ => 0,
    }
}

/// An unordered product of two amplitudes, stored with `first <= second`.
pub type Pair = (Contribution, Contribution);

fn pair(a: Contribution, b: Contribution) -> Pair {
    if a <= b { (a, b) } else { (b, a) }
}

/// Every product of two `g g -> H g` amplitudes that satisfies all `constraints`.
pub fn select_pairs(constraints: &[OrderConstraint]) -> BTreeSet<Pair> {
    let mut selected = BTreeSet::new();
    for (i, &a) in CONTRIBUTIONS.iter().enumerate() {
        for &b in &CONTRIBUTIONS[i..] {
            if constraints.iter().all(|constraint| {
                amplitude_order(a, constraint.order) + amplitude_order(b, constraint.order)
                    == constraint.value
            }) {
                selected.insert((a, b));
            }
        }
    }
    selected
}

/// The products of amplitudes a term adds up, with their multiplicities: `|a|^2` counts
/// a diagonal pair once and `2 Re(a conj b)` an off-diagonal one once.
pub fn term_pairs(term: &Term) -> BTreeMap<Pair, u32> {
    let mut pairs = BTreeMap::new();
    if term.is_square() {
        let side: Vec<Contribution> = term.left().iter().copied().collect();
        for (i, &a) in side.iter().enumerate() {
            for &b in &side[i..] {
                *pairs.entry(pair(a, b)).or_insert(0) += 1;
            }
        }
    } else {
        // 2 Re(A_L conj A_R) = sum over a in L, b in R of 2 Re(A_a conj A_b); a diagonal
        // product 2 Re(A_c conj A_c) is twice |A_c|^2.
        for &a in term.left() {
            for &b in term.right() {
                *pairs.entry(pair(a, b)).or_insert(0) += if a == b { 2 } else { 1 };
            }
        }
    }
    pairs
}

fn short_name(contribution: Contribution) -> &'static str {
    match contribution {
        Contribution::Heft => "HEFT",
        Contribution::TopLoop => "top",
        Contribution::EwW => "W",
        Contribution::EwZ => "Z",
        Contribution::BottomLoop => "bottom",
        other => other.plugin_switch().expect("a QCD piece"),
    }
}

fn identifier_name(contribution: Contribution) -> &'static str {
    match contribution {
        Contribution::Heft => "heft",
        Contribution::TopLoop => "top",
        Contribution::EwW => "w",
        Contribution::EwZ => "z",
        Contribution::BottomLoop => "bottom",
        other => other.plugin_switch().expect("a QCD piece"),
    }
}

/// The QCD groups of [`crate::qcd`] with their names, largest first.
const QCD_GROUPS: [(&str, &[Contribution]); 4] = [
    ("qcd2l", &Contribution::QCD_TWO_LOOP),
    (
        "qcd2lt",
        &[
            Contribution::TopTwoLoopQcd,
            Contribution::TopTwoLoopTopBubble,
            Contribution::TopTwoLoopBottomBubble,
        ],
    ),
    (
        "qcd2lb",
        &[
            Contribution::BottomTwoLoopQcd,
            Contribution::BottomTwoLoopBottomBubble,
            Contribution::BottomTwoLoopTopBubble,
        ],
    ),
    ("qcd1l", &[Contribution::TopLoop, Contribution::BottomLoop]),
];

/// The contributions of a name of [`parse_side`] that is not one of the four
/// `g g > H g` amplitudes: the QCD pieces and groups.
fn qcd_name(name: &str) -> Option<Vec<Contribution>> {
    if let Some((_, members)) = QCD_GROUPS.iter().find(|(group, _)| *group == name) {
        return Some(members.to_vec());
    }
    let single = match name {
        "bottom" | "b" | "bottomloop" | "bottom-loop" | "bottom_loop" => Contribution::BottomLoop,
        "ytqcd" => Contribution::TopTwoLoopQcd,
        "ytmt" => Contribution::TopTwoLoopTopBubble,
        "ytmb" => Contribution::TopTwoLoopBottomBubble,
        "ybqcd" => Contribution::BottomTwoLoopQcd,
        "ybmb" => Contribution::BottomTwoLoopBottomBubble,
        "ybmt" => Contribution::BottomTwoLoopTopBubble,
        _ => return None,
    };
    Some(vec![single])
}

/// Whether any contribution of a term is a QCD piece beyond the original `top`.
fn has_qcd_piece(term: &Term) -> bool {
    term.contributions()
        .iter()
        .any(|c| c.is_qcd() && *c != Contribution::TopLoop)
}

/// The names of a set of contributions, with `W` and `Z` together written `EW`.
fn side_names<'a>(
    side: &BTreeSet<Contribution>,
    name: impl Fn(Contribution) -> &'a str,
    ew: &'a str,
) -> Vec<&'a str> {
    let both = side.contains(&Contribution::EwW) && side.contains(&Contribution::EwZ);
    let mut names = Vec::new();
    // QCD groups contained in the side are written with their group names.
    let mut grouped: BTreeSet<Contribution> = BTreeSet::new();
    for (group, members) in QCD_GROUPS {
        if members.iter().all(|c| side.contains(c) && !grouped.contains(c)) {
            grouped.extend(members.iter().copied());
            names.push(group);
        }
    }
    for &contribution in side {
        if grouped.contains(&contribution) {
            continue;
        }
        match contribution {
            Contribution::EwW | Contribution::EwZ if both => {
                if contribution == Contribution::EwW {
                    names.push(ew);
                }
            }
            other => names.push(name(other)),
        }
    }
    names
}

/// Readable name of one side, e.g. `HEFT`, `EW` or `HEFT+top`.
fn side_label(side: &BTreeSet<Contribution>) -> String {
    side_names(side, short_name, "EW").join("+")
}

/// Rank used to put the "heavier" side of an interference first, as in `2Re(EW HEFT*)`.
fn rank(contribution: Contribution) -> u32 {
    match contribution {
        Contribution::Heft => 0,
        Contribution::TopLoop => 1,
        Contribution::EwZ => 2,
        Contribution::EwW => 3,
        Contribution::BottomLoop => 4,
        Contribution::TopTwoLoopQcd => 5,
        Contribution::TopTwoLoopTopBubble => 6,
        Contribution::TopTwoLoopBottomBubble => 7,
        Contribution::BottomTwoLoopQcd => 8,
        Contribution::BottomTwoLoopBottomBubble => 9,
        Contribution::BottomTwoLoopTopBubble => 10,
    }
}

fn ordered_sides(term: &Term) -> (&BTreeSet<Contribution>, &BTreeSet<Contribution>) {
    let top = |side: &BTreeSet<Contribution>| side.iter().map(|&c| rank(c)).max();
    if top(term.right()) > top(term.left()) {
        (term.right(), term.left())
    } else {
        (term.left(), term.right())
    }
}

/// The readable name of a term: `|S|^2` or `2Re(L R*)`.
pub fn term_name(term: &Term) -> String {
    if term.is_square() {
        return format!("|{}|^2", side_label(term.left()));
    }
    let (left, right) = ordered_sides(term);
    let wrap = |side: &BTreeSet<Contribution>| {
        let label = side_label(side);
        if side_names(side, short_name, "EW").len() > 1 {
            format!("({label})")
        } else {
            label
        }
    };
    format!("2Re({} {}*)", wrap(left), wrap(right))
}

/// The identifier of a term (`ew2`, `heft_top2`, `ew_heft`), or `None` for an
/// interference whose sides are sums.
pub fn term_identifier(term: &Term) -> Option<String> {
    if term.is_square() {
        return Some(format!(
            "{}2",
            side_names(term.left(), identifier_name, "ew").join("_")
        ));
    }
    let (left, right) = ordered_sides(term);
    let left = side_names(left, identifier_name, "ew");
    let right = side_names(right, identifier_name, "ew");
    (left.len() == 1 && right.len() == 1).then(|| format!("{}_{}", left[0], right[0]))
}

/// Pair index of `(a, b)` with `a <= b` among the ten products of four amplitudes.
fn pair_bit(pair: Pair) -> u16 {
    let index = |c: Contribution| CONTRIBUTIONS.iter().position(|&x| x == c).unwrap_or(0);
    let (i, j) = (index(pair.0), index(pair.1));
    // Rows: i = 0 -> bits 0..4, i = 1 -> 4..7, i = 2 -> 7..9, i = 3 -> 9.
    let offsets = [0usize, 4, 7, 9];
    1 << (offsets[i] + (j - i))
}

fn set_of(mask: u8) -> BTreeSet<Contribution> {
    CONTRIBUTIONS
        .iter()
        .enumerate()
        .filter(|(i, _)| mask & (1 << i) != 0)
        .map(|(_, &c)| c)
        .collect()
}

/// Every square and every interference of disjoint sides, with the pairs it covers.
fn candidates() -> Vec<(Term, u16)> {
    let mut list = Vec::new();
    let mask_of = |term: &Term| {
        term_pairs(term)
            .keys()
            .fold(0u16, |mask, &pair| mask | pair_bit(pair))
    };
    for s in 1u8..16 {
        let side: Vec<Contribution> = set_of(s).into_iter().collect();
        let term = Term::squared(&side).expect("a non-empty side");
        let mask = mask_of(&term);
        list.push((term, mask));
    }
    for l in 1u8..16 {
        for r in (l + 1)..16 {
            if l & r != 0 {
                continue;
            }
            let term = canonical_interference(set_of(l), set_of(r)).expect("non-empty sides");
            let mask = mask_of(&term);
            list.push((term, mask));
        }
    }
    list
}

/// The fewest terms whose products cover `remaining` exactly once.
fn cover(
    remaining: u16,
    candidates: &[(Term, u16)],
    chosen: &mut Vec<usize>,
    best: &mut Option<Vec<usize>>,
) {
    if best.as_ref().is_some_and(|b| chosen.len() >= b.len()) {
        return;
    }
    if remaining == 0 {
        *best = Some(chosen.clone());
        return;
    }
    let lowest = remaining & remaining.wrapping_neg();
    for (index, (_, mask)) in candidates.iter().enumerate() {
        if mask & lowest != 0 && mask & !remaining == 0 {
            chosen.push(index);
            cover(remaining & !mask, candidates, chosen, best);
            chosen.pop();
        }
    }
}

/// The fewest [`Term`]s whose sum is the sum of the given products of amplitudes (each
/// counted once). Products of the four `g g > H g` amplitudes of [`CONTRIBUTIONS`] are
/// merged into the fewest squares and interferences; as soon as a product involves a QCD
/// piece beyond `top` (`bottom`, the two-loop pieces), every product is kept as its own
/// term (`|a|^2` or `2Re(a b*)`), as for the other sums with QCD pieces.
///
/// # Errors
/// [`Error::InvalidInput`] for an empty set.
pub fn decompose(pairs: &BTreeSet<Pair>) -> Result<Vec<Term>> {
    if pairs.is_empty() {
        return Err(Error::InvalidInput(
            "the selection contains no product of amplitudes".into(),
        ));
    }
    if pairs
        .iter()
        .any(|&(a, b)| !CONTRIBUTIONS.contains(&a) || !CONTRIBUTIONS.contains(&b))
    {
        return pairs
            .iter()
            .map(|&(a, b)| {
                if a == b {
                    Term::squared(&[a])
                } else {
                    canonical_interference(BTreeSet::from([a]), BTreeSet::from([b]))
                }
            })
            .collect();
    }
    let target = pairs.iter().fold(0u16, |mask, &p| mask | pair_bit(p));
    let candidates = candidates();
    let mut best = None;
    cover(target, &candidates, &mut Vec::new(), &mut best);
    let best = best.expect("single products always cover");
    Ok(best
        .into_iter()
        .map(|index| candidates[index].0.clone())
        .collect())
}

/// The shortest constraint string of the old model that selects exactly `pairs`, if
/// one exists.
pub fn orders_for(pairs: &BTreeSet<Pair>) -> Option<String> {
    const FREE: [&str; 5] = ["GGGHQCD", "GGGHEW", "ZZ", "WW", "GGGHEFT"];
    // The old model's orders describe the four amplitudes of CONTRIBUTIONS only.
    if pairs
        .iter()
        .any(|&(a, b)| !CONTRIBUTIONS.contains(&a) || !CONTRIBUTIONS.contains(&b))
    {
        return None;
    }
    let mut best: Option<Vec<OrderConstraint>> = None;
    for code in 0..4u32.pow(FREE.len() as u32) {
        let mut constraints = Vec::new();
        let mut rest = code;
        for order in FREE {
            let choice = rest % 4;
            rest /= 4;
            if choice > 0 {
                constraints.push(OrderConstraint {
                    order,
                    value: choice - 1,
                });
            }
        }
        if constraints.is_empty() || select_pairs(&constraints) != *pairs {
            continue;
        }
        constraints.sort_by_key(|c| order_rank(c.order));
        // Fewest constraints, then fewest constraints of the form X^2==0 (so that
        // 2Re(EW HEFT*) reads GGGHEW^2==1 GGGHEFT^2==1 as in the old commands), then the
        // smallest sum of the values.
        let key = |list: &[OrderConstraint]| {
            (
                list.len(),
                list.iter().filter(|c| c.value == 0).count(),
                list.iter().map(|c| c.value).sum::<u32>(),
            )
        };
        let better = match &best {
            None => true,
            Some(current) => key(&constraints) < key(current),
        };
        if better {
            best = Some(constraints);
        }
    }
    if best.is_none() && pairs.len() == 10 {
        // Every product: the only constraint the old commands always carried.
        return Some("QCD^2==6".into());
    }
    best.map(|constraints| {
        constraints
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(" ")
    })
}

/// Parse one side of a readable name: a name, or names joined by `+`, optionally in
/// parentheses.
fn parse_side(text: &str) -> Result<BTreeSet<Contribution>> {
    let trimmed = text.trim();
    let inner = trimmed
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .unwrap_or(trimmed);
    let mut side = BTreeSet::new();
    for name in inner.split('+') {
        let name = name.trim().to_ascii_lowercase();
        let members = match name.as_str() {
            "heft" => vec![Contribution::Heft],
            "top" | "toploop" | "top-loop" | "top_loop" => vec![Contribution::TopLoop],
            "w" => vec![Contribution::EwW],
            "z" => vec![Contribution::EwZ],
            "ew" => vec![Contribution::EwW, Contribution::EwZ],
            other => match qcd_name(other) {
                Some(members) => members,
                None => {
                    return Err(Error::InvalidInput(format!(
                        "unknown amplitude '{}' in '{text}' (known: HEFT, top, W, Z, EW, \
                         bottom, ytqcd, ytmt, ytmb, ybqcd, ybmb, ybmt, qcd1l, qcd2l, qcd2lt, \
                         qcd2lb)",
                        name.trim()
                    )));
                }
            },
        };
        // A coherent sum has each amplitude once: a repeated one (|qcd1l+bottom|^2, whose
        // qcd1l already holds bottom) is an error, not silently dropped.
        for contribution in members {
            if !side.insert(contribution) {
                return Err(Error::InvalidInput(format!(
                    "'{text}' names the amplitude {} more than once (a group such as qcd1l, \
                     qcd2l or EW already contains its members)",
                    short_name(contribution)
                )));
            }
        }
    }
    Ok(side)
}

fn sides_disjoint(left: &BTreeSet<Contribution>, right: &BTreeSet<Contribution>) -> bool {
    left.is_disjoint(right)
}

/// `2 Re(L conj R)` with the "heavier" side first (the value does not depend on the
/// order), so that equal interferences compare equal.
fn canonical_interference(
    left: BTreeSet<Contribution>,
    right: BTreeSet<Contribution>,
) -> Result<Term> {
    let top = |side: &BTreeSet<Contribution>| side.iter().map(|&c| rank(c)).max();
    let (left, right) = if top(&right) > top(&left) {
        (right, left)
    } else {
        (left, right)
    };
    let left: Vec<Contribution> = left.into_iter().collect();
    let right: Vec<Contribution> = right.into_iter().collect();
    Term::interference(&left, &right)
}

/// Parse a readable name or an identifier into a term.
fn parse_readable(text: &str) -> Result<Term> {
    let trimmed = text.trim();
    let invalid = || {
        Error::InvalidInput(format!(
            "'{trimmed}' is not a term: use a name such as |EW|^2 or 2Re(EW HEFT*), an \
             identifier such as ew2 or ew_heft, or coupling orders such as \
             GGGHEW^2==1 GGGHEFT^2==1"
        ))
    };
    if let Some(rest) = trimmed.strip_prefix('|') {
        let (inside, power) = rest.split_once('|').ok_or_else(invalid)?;
        if !matches!(power.trim(), "^2" | "**2" | "\u{b2}") {
            return Err(invalid());
        }
        let side: Vec<Contribution> = parse_side(inside)?.into_iter().collect();
        return Term::squared(&side);
    }
    let lower = trimmed.to_ascii_lowercase();
    let compact: String = lower.chars().filter(|c| !c.is_whitespace()).collect();
    if compact.starts_with("2re(") || compact.starts_with("2*re(") {
        let open = trimmed.find('(').ok_or_else(invalid)?;
        let inner = trimmed[open + 1..]
            .trim_end()
            .strip_suffix(')')
            .ok_or_else(invalid)?
            .trim();
        let inner = inner.strip_suffix('*').ok_or_else(invalid)?.trim_end();
        let (left, right) = if inner.starts_with('(') {
            let close = inner.find(')').ok_or_else(invalid)?;
            (&inner[..=close], &inner[close + 1..])
        } else {
            inner
                .split_once(|c: char| c.is_whitespace())
                .ok_or_else(invalid)?
        };
        let left = parse_side(left)?;
        let right = parse_side(right)?;
        if !sides_disjoint(&left, &right) {
            return Err(Error::InvalidInput(format!(
                "'{trimmed}': the two sides of an interference must not share an amplitude"
            )));
        }
        return canonical_interference(left, right);
    }
    // Identifiers.
    if !compact.is_empty()
        && compact
            .chars()
            .all(|c| c.is_ascii_lowercase() || c == '_' || c.is_ascii_digit())
    {
        if let Some(names) = compact.strip_suffix('2') {
            let side = parse_side(&names.replace('_', "+"))?;
            let side: Vec<Contribution> = side.into_iter().collect();
            return Term::squared(&side);
        }
        if let Some((left, right)) = compact.split_once('_')
            && !right.contains('_')
        {
            let left = parse_side(left)?;
            let right = parse_side(right)?;
            if !sides_disjoint(&left, &right) {
                return Err(invalid());
            }
            return canonical_interference(left, right);
        }
    }
    Err(invalid())
}

/// The plugin's coupling orders (`GGHG1LQCD`, `GGHG2LQCD`, `QQHG1LQCD`, `QQHG2LQCD`,
/// `PPHJ`) as a term, or `None` if the text has none of them (module documentation).
fn parse_qcd_orders(text: &str) -> Result<Option<Term>> {
    let upper = text.to_ascii_uppercase();
    if !["GGHG1LQCD", "GGHG2LQCD", "QQHG1LQCD", "QQHG2LQCD"]
        .iter()
        .any(|order| upper.contains(order))
    {
        return Ok(None);
    }
    // The orders of every amplitude of the plugin (`UFO_model_gggH/couplings.py`): one of
    // `*1LQCD` and `*2LQCD` is 1, and `PPHJ`, `QCD` and `QED` are 1, 5 and 1. Every
    // constraint applies to the products of two amplitudes, as in MadGraph; the gluon
    // (`GGHG`) and quark (`QQHG`) spellings are the same order here.
    const PRODUCT_ORDERS: [(&str, u32); 3] = [("PPHJ", 2), ("QCD", 10), ("QED", 2)];
    let mut given: BTreeMap<&'static str, (u32, String)> = BTreeMap::new();
    for token in upper.split_whitespace() {
        let normalised = token.replace("^2", "").replace("==", "=");
        let Some((order, value)) = normalised.split_once('=') else {
            return Err(Error::InvalidInput(format!(
                "'{token}' in '{text}' is not a coupling-order constraint"
            )));
        };
        let value: u32 = value.parse().map_err(|_| {
            Error::InvalidInput(format!("'{token}' in '{text}' is not a coupling-order constraint"))
        })?;
        let key = match order {
            "GGHG1LQCD" | "QQHG1LQCD" => "1LQCD",
            "GGHG2LQCD" | "QQHG2LQCD" => "2LQCD",
            "PPHJ" => "PPHJ",
            "QCD" => "QCD",
            "QED" => "QED",
            other => {
                return Err(Error::InvalidInput(format!(
                    "the coupling order {other} cannot be combined with the plugin's QCD orders \
                     in '{text}'"
                )));
            }
        };
        if let Some((previous, first)) = given.get(key)
            && *previous != value
        {
            return Err(Error::InvalidInput(format!(
                "contradicting constraints {first} and {token} in '{text}'"
            )));
        }
        given.insert(key, (value, token.to_string()));
    }
    for (order, required) in PRODUCT_ORDERS {
        if let Some((value, token)) = given.get(order)
            && *value != required
        {
            return Err(Error::InvalidInput(format!(
                "'{text}' selects no QCD term: every product of two of the plugin's amplitudes \
                 has {order}^2=={required}, not {token}"
            )));
        }
    }
    let order = |key: &str| given.get(key).map_or(0, |(value, _)| *value);
    let one_loop: Vec<Contribution> = vec![Contribution::TopLoop, Contribution::BottomLoop];
    let two_loop: Vec<Contribution> = Contribution::QCD_TWO_LOOP.to_vec();
    let term = match (order("1LQCD"), order("2LQCD")) {
        (2, 0) => Term::squared(&one_loop)?,
        (1, 1) => Term::interference(&two_loop, &one_loop)?,
        (0, 2) => Term::squared(&two_loop)?,
        (a, b) => {
            return Err(Error::InvalidInput(format!(
                "'{text}' selects no QCD term: the one- and two-loop orders must add up to 2 \
                 (got {a} and {b})"
            )));
        }
    };
    Ok(Some(term))
}

/// A matrix-element quantity: one [`Term`] or a sum of terms, with its readable name
/// (module documentation).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct NamedTerm {
    terms: Vec<Term>,
    name: String,
}

impl NamedTerm {
    /// Parse a coupling-order string, a readable name or an identifier (module
    /// documentation). Names may be added with ` + ` (`|HEFT|^2 + |top|^2`).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for text that is none of these, or for coupling orders
    /// that select no product of amplitudes.
    pub fn parse(text: &str) -> Result<Self> {
        let trimmed = text.trim();
        if trimmed.contains('=')
            && let Some(term) = parse_qcd_orders(trimmed)?
        {
            return Ok(Self::from_term(term));
        }
        if trimmed.contains('=') {
            let constraints = parse_order_constraints(trimmed)?;
            let pairs = select_pairs(&constraints);
            if pairs.is_empty() {
                return Err(Error::InvalidInput(format!(
                    "the coupling orders '{trimmed}' select no product of g g > H g amplitudes"
                )));
            }
            return Self::from_pairs(&pairs);
        }
        // A sum of readable names: split at '+' outside |...| and (...).
        let mut parts = Vec::new();
        let (mut depth, mut bars, mut start) = (0i32, 0u32, 0usize);
        for (index, c) in trimmed.char_indices() {
            match c {
                '(' => depth += 1,
                ')' => depth -= 1,
                '|' => bars += 1,
                '+' if depth == 0 && bars % 2 == 0 => {
                    parts.push(&trimmed[start..index]);
                    start = index + 1;
                }
                _ => {}
            }
        }
        parts.push(&trimmed[start..]);
        if parts.len() == 1 {
            return Ok(Self::from_term(parse_readable(trimmed)?));
        }
        let mut pairs: BTreeMap<Pair, u32> = BTreeMap::new();
        for part in &parts {
            for (pair, count) in term_pairs(&parse_readable(part)?) {
                *pairs.entry(pair).or_insert(0) += count;
            }
        }
        let terms: Vec<Term> = parts
            .iter()
            .map(|part| parse_readable(part))
            .collect::<Result<_>>()?;
        if terms.iter().any(has_qcd_piece) {
            if pairs.values().any(|&count| count != 1) {
                return Err(Error::InvalidInput(format!(
                    "'{trimmed}' counts a product of amplitudes twice"
                )));
            }
            let name = terms.iter().map(term_name).collect::<Vec<_>>().join(" + ");
            return Ok(Self { terms, name });
        }
        if pairs.values().all(|&count| count == 1) {
            Self::from_pairs(&pairs.keys().copied().collect())
        } else {
            Err(Error::InvalidInput(format!(
                "'{trimmed}' counts a product of amplitudes twice"
            )))
        }
    }

    /// One term.
    pub fn from_term(term: Term) -> Self {
        let name = term_name(&term);
        Self {
            terms: vec![term],
            name,
        }
    }

    /// The sum of the given products of amplitudes (each once), as the fewest terms
    /// ([`decompose`]: products with QCD pieces beyond `top` stay one term each).
    ///
    /// # Errors
    /// [`Error::InvalidInput`] for an empty set.
    pub fn from_pairs(pairs: &BTreeSet<Pair>) -> Result<Self> {
        let terms = decompose(pairs)?;
        let name = terms.iter().map(term_name).collect::<Vec<_>>().join(" + ");
        Ok(Self { terms, name })
    }

    /// `|HEFT|^2`, the old `GGGHEFT^2==2`.
    pub fn heft_squared() -> Self {
        Self::from_term(Term::heft_squared())
    }

    /// `|top|^2`, the old `GGGHQCD^2==2`.
    pub fn top_squared() -> Self {
        Self::from_term(Term::top_loop_squared())
    }

    /// `|EW|^2 = |W + Z|^2`, the old `GGGHEW^2==2`.
    pub fn ew_squared() -> Self {
        Self::from_term(Term::ew_squared())
    }

    /// `2Re(EW HEFT*)`, the old `GGGHEW^2==1 GGGHEFT^2==1`.
    pub fn ew_heft() -> Self {
        Self::from_term(Term::ew_heft_interference())
    }

    /// The readable name, e.g. `2Re(EW HEFT*)`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The identifier (`ew_heft`), or `None` for a sum of several terms or an
    /// interference of sums.
    pub fn identifier(&self) -> Option<String> {
        match self.terms.as_slice() {
            [term] => term_identifier(term),
            _ => None,
        }
    }

    /// The products of amplitudes the quantity adds up, with multiplicities.
    pub fn pairs(&self) -> BTreeMap<Pair, u32> {
        let mut pairs = BTreeMap::new();
        for term in &self.terms {
            for (pair, count) in term_pairs(term) {
                *pairs.entry(pair).or_insert(0) += count;
            }
        }
        pairs
    }

    /// The shortest coupling-order string of the old model that selects this quantity,
    /// if one exists (`GGGHEW^2==1 GGGHEFT^2==1` for `2Re(EW HEFT*)`).
    pub fn orders(&self) -> Option<String> {
        let pairs = self.pairs();
        if pairs.values().any(|&count| count != 1) {
            return None;
        }
        orders_for(&pairs.keys().copied().collect())
    }

    /// The terms whose values add up to the quantity.
    pub fn terms(&self) -> &[Term] {
        &self.terms
    }

    /// Every contribution the quantity needs.
    pub fn contributions(&self) -> BTreeSet<Contribution> {
        self.terms.iter().flat_map(Term::contributions).collect()
    }

    /// Whether the quantity needs an electroweak amplitude (and hence the electroweak
    /// engine).
    pub fn needs_ew(&self) -> bool {
        self.contributions()
            .iter()
            .any(|c| matches!(c, Contribution::EwW | Contribution::EwZ))
    }

    /// The named quantities of the old interface and the other common squares and
    /// interferences, in a fixed order: `|HEFT|^2`, `|top|^2`, `|EW|^2`,
    /// `2Re(EW HEFT*)`, `2Re(top HEFT*)`, `2Re(EW top*)`, `|W|^2`, `|Z|^2`, `2Re(W Z*)`,
    /// `2Re(W HEFT*)`, `2Re(Z HEFT*)`, `2Re(W top*)`, `2Re(Z top*)`, `|HEFT+top|^2`,
    /// `|HEFT+EW|^2`, `|top+EW|^2`, `|HEFT+top+EW|^2`.
    pub fn standard() -> Vec<Self> {
        [
            "heft2",
            "top2",
            "ew2",
            "ew_heft",
            "top_heft",
            "ew_top",
            "w2",
            "z2",
            "w_z",
            "w_heft",
            "z_heft",
            "w_top",
            "z_top",
            "heft_top2",
            "heft_ew2",
            "top_ew2",
            "heft_top_ew2",
        ]
        .into_iter()
        .map(|identifier| Self::parse(identifier).expect("built-in identifiers parse"))
        .collect()
    }
}

impl From<Term> for NamedTerm {
    fn from(term: Term) -> Self {
        Self::from_term(term)
    }
}

impl FromStr for NamedTerm {
    type Err = Error;

    fn from_str(text: &str) -> Result<Self> {
        Self::parse(text)
    }
}

impl fmt::Display for NamedTerm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn old_coupling_orders_map_to_the_four_old_terms() {
        let cases = [
            ("GGGHEFT^2==2", Term::heft_squared()),
            ("GGGHQCD^2==2", Term::top_loop_squared()),
            ("GGGHEW^2==2", Term::ew_squared()),
            ("GGGHEW^2==1 GGGHEFT^2==1", Term::ew_heft_interference()),
            (
                "GGGHEFT^2==1 GGGHEW^2==1 QCD^2==6",
                Term::ew_heft_interference(),
            ),
            ("QCD=6 GGGHEW=1 GGGHEFT=1", Term::ew_heft_interference()),
            ("gggheft^2==2", Term::heft_squared()),
        ];
        for (text, term) in cases {
            let named = NamedTerm::parse(text).unwrap();
            assert_eq!(named.terms(), &[term.clone()], "{text}");
            assert_eq!(named.name(), term_name(&term));
        }
    }

    #[test]
    fn names_identifiers_and_orders_agree() {
        let table = [
            ("|HEFT|^2", "heft2", "GGGHEFT^2==2"),
            ("|top|^2", "top2", "GGGHQCD^2==2"),
            ("|EW|^2", "ew2", "GGGHEW^2==2"),
            ("2Re(EW HEFT*)", "ew_heft", "GGGHEW^2==1 GGGHEFT^2==1"),
            ("2Re(top HEFT*)", "top_heft", "GGGHQCD^2==1 GGGHEFT^2==1"),
            ("2Re(EW top*)", "ew_top", "GGGHQCD^2==1 GGGHEW^2==1"),
            ("|W|^2", "w2", "WW^2==2"),
            ("|Z|^2", "z2", "ZZ^2==2"),
            ("2Re(W Z*)", "w_z", "ZZ^2==1 WW^2==1"),
            ("|top+EW|^2", "top_ew2", "GGGHEFT^2==0"),
            ("|HEFT+top+EW|^2", "heft_top_ew2", "QCD^2==6"),
        ];
        for (name, identifier, orders) in table {
            for text in [name, identifier, orders] {
                let named = NamedTerm::parse(text).unwrap();
                assert_eq!(named.name(), name, "{text}");
                assert_eq!(named.identifier().as_deref(), Some(identifier), "{text}");
                assert_eq!(named.orders().as_deref(), Some(orders), "{text}");
            }
        }
    }

    #[test]
    fn interferences_of_sums_and_sums_of_terms() {
        assert_eq!(
            NamedTerm::parse("2Re(HEFT EW*)").unwrap().terms(),
            &[Term::ew_heft_interference()]
        );
        let named = NamedTerm::parse("2Re((HEFT+top) EW*)").unwrap();
        assert_eq!(named.name(), "2Re(EW (HEFT+top)*)");
        assert_eq!(named.orders().as_deref(), Some("GGGHEW^2==1"));
        assert_eq!(named.identifier(), None);
        let sum = NamedTerm::parse("|HEFT|^2 + |top|^2").unwrap();
        assert_eq!(sum.terms().len(), 2);
        assert_eq!(sum.name(), "|HEFT|^2 + |top|^2");
        // Three pieces that make one coherent square are merged.
        let merged = NamedTerm::parse("|W|^2 + |Z|^2 + 2Re(W Z*)").unwrap();
        assert_eq!(merged.terms(), &[Term::ew_squared()]);
        assert!(NamedTerm::parse("|EW|^2 + |W|^2").is_err());
    }

    #[test]
    fn every_selection_decomposes_exactly() {
        // All 1023 non-empty sets of the ten products.
        let all: Vec<Pair> = select_pairs(&[OrderConstraint {
            order: "QCD",
            value: 6,
        }])
        .into_iter()
        .collect();
        assert_eq!(all.len(), 10);
        for code in 1u32..1024 {
            let pairs: BTreeSet<Pair> = all
                .iter()
                .enumerate()
                .filter(|(i, _)| code & (1 << i) != 0)
                .map(|(_, &p)| p)
                .collect();
            let named = NamedTerm::from_pairs(&pairs).unwrap();
            let covered = named.pairs();
            assert!(covered.values().all(|&c| c == 1));
            assert_eq!(covered.keys().copied().collect::<BTreeSet<_>>(), pairs);
        }
    }

    #[test]
    fn errors_are_clear() {
        for text in [
            "",
            "GGGHFOO^2==1",
            "GGGHEW^2==1 GGGHEW^2==2",
            "QCD^2==4",
            "|HEFT|^3",
            "2Re(EW EW*)",
            "|charm|^2",
            "2Re(qcd1l top*)",
            "GGHG1LQCD^2==1",
            "GGHG1LQCD^2==2 GGGHEW^2==1",
            "nonsense",
        ] {
            let error = NamedTerm::parse(text).unwrap_err();
            assert!(matches!(error, Error::InvalidInput(_)), "{text}: {error}");
        }
    }

    #[test]
    fn qcd_names_groups_and_plugin_orders() {
        let validation = NamedTerm::parse("2Re((ytqcd+ytmt) top*)").unwrap();
        assert_eq!(validation.terms().len(), 1);
        let term = &validation.terms()[0];
        assert_eq!(
            term.left(),
            &BTreeSet::from([Contribution::TopTwoLoopQcd, Contribution::TopTwoLoopTopBubble])
        );
        assert_eq!(term.right(), &BTreeSet::from([Contribution::TopLoop]));
        assert_eq!(validation.name(), "2Re((ytqcd+ytmt) top*)");
        assert_eq!(validation.orders(), None);
        // Groups, identifiers and the plugin's coupling orders.
        let full = NamedTerm::parse("2Re(qcd2l qcd1l*)").unwrap();
        assert_eq!(full.name(), "2Re(qcd2l qcd1l*)");
        assert_eq!(
            NamedTerm::parse("GGHG1LQCD^2==1 GGHG2LQCD^2==1 PPHJ^2==2").unwrap().terms(),
            full.terms()
        );
        assert_eq!(
            NamedTerm::parse("QQHG1LQCD^2==2").unwrap().terms(),
            NamedTerm::parse("qcd1l2").unwrap().terms()
        );
        assert_eq!(NamedTerm::parse("|top+bottom|^2").unwrap().name(), "|qcd1l|^2");
        assert_eq!(NamedTerm::parse("bottom2").unwrap().name(), "|bottom|^2");
        assert_eq!(NamedTerm::parse("ytmb_bottom").unwrap().identifier().as_deref(), Some("ytmb_bottom"));
        assert_eq!(NamedTerm::parse("|qcd2lt|^2").unwrap().terms()[0].left().len(), 3);
        // Sums with QCD pieces keep their terms.
        let sum = NamedTerm::parse("|top|^2 + |bottom|^2").unwrap();
        assert_eq!(sum.terms().len(), 2);
        assert!(NamedTerm::parse("|top|^2 + |qcd1l|^2").is_err());
        // The four old terms are unchanged.
        assert_eq!(NamedTerm::parse("GGGHQCD^2==2").unwrap().name(), "|top|^2");
    }

    #[test]
    fn every_plugin_order_constraint_applies() {
        let one_loop = NamedTerm::parse("qcd1l2").unwrap();
        for text in [
            "GGHG1LQCD^2==2",
            "GGHG1LQCD^2==2 GGHG2LQCD^2==0 PPHJ^2==2",
            "GGHG1LQCD^2==2 PPHJ^2==2 QCD^2==10 QED^2==2",
            "GGHG1LQCD^2==2 QQHG1LQCD^2==2",
            "PPHJ^2==2 GGHG1LQCD^2==2 PPHJ^2==2",
        ] {
            assert_eq!(NamedTerm::parse(text).unwrap().terms(), one_loop.terms(), "{text}");
        }
        // Unsatisfiable constraints and contradicting repeats select nothing.
        for text in [
            "GGHG1LQCD^2==2 PPHJ^2==0",
            "GGHG1LQCD^2==2 PPHJ^2==4",
            "GGHG1LQCD^2==2 QCD^2==6",
            "GGHG1LQCD^2==1 GGHG2LQCD^2==1 QED^2==4",
            "GGHG1LQCD^2==2 GGHG1LQCD^2==1",
            "GGHG1LQCD^2==2 QQHG1LQCD^2==0",
            "GGHG2LQCD^2==2 PPHJ^2==2 PPHJ^2==1",
        ] {
            let error = NamedTerm::parse(text).unwrap_err();
            assert!(matches!(error, Error::InvalidInput(_)), "{text}: {error}");
        }
    }

    #[test]
    fn pairs_with_qcd_pieces_keep_their_contributions() {
        let bottom = (Contribution::BottomLoop, Contribution::BottomLoop);
        let single = NamedTerm::from_pairs(&BTreeSet::from([bottom])).unwrap();
        assert_eq!(single.name(), "|bottom|^2");
        assert_eq!(single.contributions(), BTreeSet::from([Contribution::BottomLoop]));
        let pairs = BTreeSet::from([
            bottom,
            pair(Contribution::TopLoop, Contribution::BottomLoop),
            pair(Contribution::Heft, Contribution::TopTwoLoopQcd),
            (Contribution::Heft, Contribution::Heft),
        ]);
        let sum = NamedTerm::from_pairs(&pairs).unwrap();
        assert_eq!(sum.terms().len(), 4);
        assert!(sum.pairs().values().all(|&count| count == 1));
        assert_eq!(sum.pairs().keys().copied().collect::<BTreeSet<_>>(), pairs);
        assert_eq!(sum.orders(), None);
        // The four g g > H g amplitudes are still merged into the fewest terms.
        let ew = NamedTerm::from_pairs(&NamedTerm::ew_squared().pairs().keys().copied().collect()).unwrap();
        assert_eq!(ew.name(), "|EW|^2");
    }

    #[test]
    fn a_sum_names_each_amplitude_once() {
        for text in [
            "|qcd1l+bottom|^2",
            "|top+top|^2",
            "|EW+W|^2",
            "2Re((qcd1l+bottom) ytqcd*)",
            "2Re(qcd2l (ytqcd+qcd2lt)*)",
            "top_top2",
        ] {
            let error = NamedTerm::parse(text).unwrap_err();
            assert!(matches!(error, Error::InvalidInput(_)), "{text}: {error}");
        }
        assert_eq!(NamedTerm::parse("|qcd1l|^2").unwrap().name(), "|qcd1l|^2");
        assert_eq!(NamedTerm::parse("|W+Z|^2").unwrap().name(), "|EW|^2");
    }
}
